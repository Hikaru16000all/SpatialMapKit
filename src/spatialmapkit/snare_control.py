"""Full-reference GSE126074 RNA/ATAC assay control, explicitly not a spatial benchmark."""
import gzip
import json
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
from scipy.io import mminfo, mmread

from .errors import ContractError
from .matching import checked_ids
from .resources import Budget, preflight
from .workflow import code_identity, write_json

PREFIX = "GSE126074_AdBrainCortex_SNAREseq_"


def source_paths(source):
    root = Path(source)
    return {name: root / f"{PREFIX}{name}.gz" for name in (
        "cDNA.barcodes.tsv", "cDNA.genes.tsv", "cDNA.counts.mtx",
        "chromatin.barcodes.tsv", "chromatin.peaks.tsv", "chromatin.counts.mtx")}


def load_control_config(path):
    path = Path(path).resolve()
    config = json.loads(path.read_text(encoding="utf-8"))
    if (not isinstance(config, dict) or set(config) != {"schema_version", "source", "output", "query_cells", "budget"}
            or config["schema_version"] != 1):
        raise ContractError("SNARE control requires schema_version, source, output, query_cells and budget")
    if not isinstance(config["query_cells"], int) or isinstance(config["query_cells"], bool) or config["query_cells"] < 1:
        raise ContractError("query_cells must explicitly select a positive prefix length for the assay control")
    for key in ("source", "output"):
        if not isinstance(config[key], str) or not config[key]:
            raise ContractError("source and output paths required")
        config[key] = str((path.parent / config[key]).resolve())
    Budget(**config["budget"])
    return config


def inspect_control(config):
    output = Path(config["output"])
    files = source_paths(config["source"])
    if not all(path.is_file() for path in files.values()) or output.exists() or not output.parent.is_dir():
        raise ContractError("all six original source files must exist and output must be new with an existing parent")
    shapes = {}
    for assay in ("cDNA", "chromatin"):
        with gzip.open(files[f"{assay}.counts.mtx"], "rb") as stream:
            info = mminfo(stream)
        if info[3:] != ("coordinate", "integer", "general"):
            raise ContractError("expected original integer general coordinate Matrix Market assay")
        if info[1] < config["query_cells"]:
            raise ContractError("query_cells exceeds original assay cell count")
        shapes[assay] = list(info[:3])
    estimated = sum(info[2] * 128 + (info[0] + info[1]) * 256 for info in shapes.values()) + 256 * 1024**2
    report = preflight(estimated, Budget(**config["budget"]), output.parent)
    return dict(report, source_shapes_features_cells_nnz=shapes, control_only=True,
                full_reference_pool=True, spatial_coordinates_invented=False)


def read_axis(path):
    with gzip.open(path, "rt", encoding="utf-8") as stream:
        values = [line.rstrip("\r\n") for line in stream]
    if any("\t" in value for value in values):
        raise ContractError("expected one original identifier per source axis row")
    return checked_ids(values, "original assay IDs")


def execute_control(config):
    inspection = inspect_control(config)
    root = Path(config["output"])
    root.mkdir()
    write_json(root / "run_config.json", dict(config, code_version=code_identity()))
    write_json(root / "preflight.json", inspection)
    try:
        files = source_paths(config["source"])
        assays = {}
        for assay, axis in (("cDNA", "genes"), ("chromatin", "peaks")):
            cells = read_axis(files[f"{assay}.barcodes.tsv"])
            features = read_axis(files[f"{assay}.{axis}.tsv"])
            with gzip.open(files[f"{assay}.counts.mtx"], "rb") as stream:
                matrix = mmread(stream).T.tocsr()
            if matrix.shape != (len(cells), len(features)) or not np.isfinite(matrix.data).all() or (matrix.data < 0).any():
                raise ContractError("source assay shape/count contract failed")
            assays[assay] = ad.AnnData(matrix, obs=pd.DataFrame(index=list(cells)), var=pd.DataFrame(index=list(features)))
        rna, atac = assays["cDNA"], assays["chromatin"]
        if set(rna.obs_names) != set(atac.obs_names):
            raise ContractError("RNA/ATAC complete barcode sets differ; no pairing by position or silent intersection")
        atac = atac[rna.obs_names].copy()
        rna.write_h5ad(root / "reference_rna.h5ad")
        atac.write_h5ad(root / "reference_atac.h5ad")
        for filename, original in (("reference_rna.h5ad", rna), ("reference_atac.h5ad", atac)):
            reloaded = ad.read_h5ad(root / filename)
            if (reloaded.obs_names.tolist() != original.obs_names.tolist()
                    or reloaded.var_names.tolist() != original.var_names.tolist()
                    or (reloaded.X != original.X).nnz):
                raise ContractError("written assay differs from original loaded source counts/axes")
            del reloaded
        n = config["query_cells"]
        query = rna[:n].copy()
        query.obs_names = [f"assay_query:{i}" for i in range(n)]
        query.write_h5ad(root / "query_rna.h5ad")
        evaluator = root / "evaluator"
        evaluator.mkdir()
        observed = atac[:n].copy()
        observed.obs_names = query.obs_names.copy()
        observed.write_h5ad(evaluator / "observed_atac.h5ad")
        write_json(evaluator / "identity_truth.json", dict(zip(query.obs_names, rna.obs_names[:n])))
        mapping = {"schema_version": 1, "task": "cell_unique", "method": "cosine",
            "spatial": "query_rna.h5ad", "reference": "reference_rna.h5ad",
            "paired_modalities": {"atac": "reference_atac.h5ad"}, "output": "mapping_cosine",
            "budget": config["budget"]}
        write_json(root / "mapping.json", mapping)
        write_json(root / "evaluate.json", {"schema_version": 1, "cases": [{
            "case_id": "snare_assay_control", "dataset_id": "GSE126074_assay_control",
            "run_directory": "mapping_cosine", "identity_truth": "evaluator/identity_truth.json",
            "modality_truth": {"atac": {"observed": "evaluator/observed_atac.h5ad",
                "evidence": "paired_measured_modality", "memory_mib": 1024, "block_features": 64}}}]})
        record = {"status": "completed", "operation": "snare_control", "dataset_id": "GSE126074_assay_control",
            "source_observation_unit": "nucleus", "source_assay": "SNARE-seq joint nuclear RNA/chromatin",
            "reference_cells": rna.n_obs, "rna_features": rna.n_vars, "atac_features": atac.n_vars,
            "rna_nnz": rna.X.nnz, "atac_nnz": atac.X.nnz, "query_cells": n,
            "complete_original_count_and_axis_roundtrip": True,
            "query_selection": "explicit first query_cells source RNA rows; reference pool unchanged",
            "query_in_reference": True, "query_feature_copy": True, "spatial_coordinates_invented": False,
            "source_axes": "original GEO one-column genes/peaks/barcodes; ATAC aligned by full barcode IDs",
            "source_paths": {name: str(path) for name, path in files.items()},
            "official_source": "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE126074",
            "replicate_limit": "processed aggregate; no reconstructed independent animal/replicate split",
            "claim": "real paired-assay end-to-end control only; not spatial accuracy, held-out biology or recommendation evidence"}
        write_json(root / "dataset.json", record)
        write_json(root / "result.json", record)
        return record
    except Exception as exc:
        write_json(root / "failure.json", {"status": "failed", "error_type": type(exc).__name__, "message": str(exc)})
        raise
