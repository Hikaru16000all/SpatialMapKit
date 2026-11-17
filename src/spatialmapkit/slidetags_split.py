"""Prepare disjoint, evaluator-separated Slide-tags RNA/ATAC inputs."""
import json
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
from scipy import io, sparse
from threadpoolctl import threadpool_limits

from .errors import ContractError
from .resources import Budget, preflight
from .workflow import code_identity, write_json


def load_split_config(path):
    path = Path(path).resolve()
    config = json.loads(path.read_text(encoding="utf-8"))
    required = {"schema_version", "source", "output", "dataset_id", "query_cells", "cell_seed", "feature_seed", "holdout_fraction", "budget"}
    if not isinstance(config, dict) or set(config) != required or config["schema_version"] != 1:
        raise ContractError("split config has missing/unknown fields or unsupported schema")
    for key in ("source", "output"):
        if not isinstance(config[key], str) or not config[key].strip():
            raise ContractError(f"{key} must be a nonempty path")
        config[key] = str((path.parent / config[key]).resolve())
    if (not isinstance(config["dataset_id"], str) or not config["dataset_id"].strip() or
            any(type(config[k]) is not int or config[k] < 0 for k in ("query_cells", "cell_seed", "feature_seed")) or
            not isinstance(config["holdout_fraction"], (int, float)) or isinstance(config["holdout_fraction"], bool) or
            not 0 < config["holdout_fraction"] < 1):
        raise ContractError("dataset, seeds, query count or holdout fraction invalid")
    Budget(**config["budget"])
    return config


def source_files(source):
    return [source / x for x in ("rna.mtx", "atac.mtx", "cell_ids.txt", "rna_feature_ids.txt", "atac_feature_ids.txt", "coordinates.tsv")]


def inspect_split(config):
    source, output = Path(config["source"]), Path(config["output"])
    files = source_files(source)
    if any(not x.is_file() for x in files) or output.exists() or not output.parent.is_dir():
        raise ContractError("source files must exist and output must be new under an existing parent")
    if np.__version__ != "2.0.2":
        raise ContractError("split requires pinned NumPy 2.0.2")
    estimate = sum(x.stat().st_size for x in files) * 12 + 1024**3
    return dict(preflight(estimate, Budget(**config["budget"]), output.parent), operation="slidetags_split_prepare",
                source_file_bytes=sum(x.stat().st_size for x in files), truth_read_by_mapping=False)


def execute_split(config):
    inspection = inspect_split(config)
    source, output = Path(config["source"]), Path(config["output"])
    def ids(name):
        result = (source / name).read_text(encoding="utf-8").splitlines()
        if not result or any(not x.strip() for x in result) or len(set(result)) != len(result):
            raise ContractError(f"{name} must have unique nonempty IDs")
        return result
    cell_ids, genes, peaks = ids("cell_ids.txt"), ids("rna_feature_ids.txt"), ids("atac_feature_ids.txt")
    q = config["query_cells"]
    if q < 1 or q > len(cell_ids) - q:
        raise ContractError("query must be nonempty and reference must be at least as large")
    with threadpool_limits(limits=1):
        rna = sparse.csr_matrix(io.mmread(source / "rna.mtx").T)
        atac = sparse.csr_matrix(io.mmread(source / "atac.mtx").T)
    if rna.shape != (len(cell_ids), len(genes)) or atac.shape != (len(cell_ids), len(peaks)):
        raise ContractError("source matrix dimensions do not match declared axes")
    for matrix in (rna, atac):
        if not np.isfinite(matrix.data).all() or (matrix.data < 0).any() or not np.equal(matrix.data, np.floor(matrix.data)).all():
            raise ContractError("source matrices must contain finite nonnegative integer-valued measurements")
    positions = pd.read_csv(source / "coordinates.tsv", sep="\t")
    if (list(positions.columns) != ["cell_id", "x", "y"] or positions.cell_id.tolist() != cell_ids or
            not np.isfinite(positions[["x", "y"]].to_numpy()).all()):
        raise ContractError("coordinate IDs/order or values disagree with source cells")
    cell_order = np.argsort(np.asarray(cell_ids))
    cell_order = cell_order[np.random.default_rng(config["cell_seed"]).permutation(len(cell_order))]
    query, reference = cell_order[:q], cell_order[q:]
    feature_order = np.argsort(np.asarray(genes))
    feature_order = feature_order[np.random.default_rng(config["feature_seed"]).permutation(len(feature_order))]
    held_count = int(len(genes) * config["holdout_fraction"])
    if held_count < 1 or len(genes) - held_count < 2:
        raise ContractError("held-out and matching RNA domains are too small")
    held, matching = feature_order[:held_count], feature_order[held_count:]
    output.mkdir()
    (output / "inputs").mkdir()
    (output / "truth").mkdir()
    def save(matrix, rows, cols, features, path, spatial=False, feature_holdout_role=None):
        obs = pd.DataFrame(index=pd.Index([cell_ids[i] for i in rows], name="cell_id"))
        var = pd.DataFrame(index=pd.Index([features[i] for i in cols], name="feature_id"))
        obj = ad.AnnData(matrix[rows, :][:, cols], obs=obs, var=var)
        if spatial:
            obj.obsm["spatial"] = positions[["x", "y"]].to_numpy()[rows]
        obj.uns["spatialmapkit_source"] = {"dataset_id": config["dataset_id"],
            "value_semantics": "source integer-valued measurements; raw-count provenance unverified",
            "coordinate_unit": "source_unit_unverified"}
        if feature_holdout_role is not None:
            mapping_forbidden = feature_holdout_role == "evaluator_only_spatial_features"
            obj.uns["spatialmapkit_feature_holdout"] = {
                "operation": "spatial_feature_holdout_prepare", "schema_version": 1,
                "dataset_id": config["dataset_id"], "role": feature_holdout_role,
                "source_path": str(source.resolve()), "mapping_input_forbidden": mapping_forbidden,
                "feature_seed": config["feature_seed"], "holdout_fraction": config["holdout_fraction"],
                "training_feature_ids": [genes[i] for i in matching],
                "heldout_feature_ids": [genes[i] for i in held]}
        obj.write_h5ad(output / path, compression="gzip")
    all_peaks = np.arange(len(peaks))
    save(rna, query, matching, genes, "inputs/query_rna.h5ad", True,
         "mapping_input_spatial_training_features")
    save(rna, reference, matching, genes, "inputs/reference_rna.h5ad")
    save(atac, reference, all_peaks, peaks, "inputs/reference_atac.h5ad")
    save(rna, reference, held, genes, "inputs/reference_rna_holdout.h5ad")
    save(atac, query, all_peaks, peaks, "truth/query_atac.h5ad", True)
    save(rna, query, held, genes, "truth/query_rna_holdout.h5ad", True,
         "evaluator_only_spatial_features")
    manifest = {"schema_version": 1, "status": "completed", "task": "cell_unique",
        "operation": "slidetags_split_prepare", "dataset_id": config["dataset_id"],
        "code_version": code_identity(), "config": config,
        "query_cell_ids": [cell_ids[i] for i in query], "reference_cell_ids": [cell_ids[i] for i in reference],
        "matching_rna_features": [genes[i] for i in matching], "heldout_rna_features": [genes[i] for i in held],
        "atac_features": peaks, "identity_truth": False, "input_truth_separate_files": True,
        "source_count_and_coordinate_units_verified": False}
    write_json(output / "manifest.json", manifest)
    write_json(output / "preflight.json", inspection)
    result = {"operation": "slidetags_split_prepare", "code_version": manifest["code_version"],
              "query_cells": len(query), "reference_cells": len(reference), "matching_rna_features": len(matching),
              "heldout_rna_features": len(held), "atac_features": len(peaks), "identity_truth": False,
        "claim": "fixed disjoint inputs and evaluator files for the named spatial export subset; no identity claim"}
    write_json(output / "result.json", result)
    return result
