"""Read original 10x paired RNA/antibody counts without replacing measured values."""
from pathlib import Path

import anndata as ad
import h5py
import numpy as np
import pandas as pd
from scipy import sparse

from .errors import ContractError, ResourceLimit
from .matching import checked_ids


def read_paired_10x(path, *, memory_gib=2):
    """Return full RNA and antibody matrices sharing their original barcode order."""
    if not isinstance(memory_gib, (int, float)) or isinstance(memory_gib, bool) or not np.isfinite(memory_gib) or memory_gib <= 0:
        raise ContractError("memory_gib must be finite and positive")
    with h5py.File(Path(path), "r") as handle:
        matrix = handle["matrix"]
        shape = tuple(int(x) for x in matrix["shape"][:])
        estimate = int(matrix["data"].size) * 64 + sum(shape) * 256 + 256 * 1024**2
        if estimate > memory_gib * 1024**3:
            raise ResourceLimit("paired 10x input exceeds declared memory estimate")
        cells = checked_ids(matrix["barcodes"].asstr()[:].tolist(), "original barcodes")
        features = matrix["features"]
        ids = features["id"].asstr()[:].tolist()
        names = features["name"].asstr()[:].tolist()
        kinds = features["feature_type"].asstr()[:].tolist()
        if shape != (len(ids), len(cells)) or len(ids) != len(names) or len(ids) != len(kinds):
            raise ContractError("10x source matrix and axes disagree")
        data = matrix["data"][:]
        if not np.isfinite(data).all() or (data < 0).any():
            raise ContractError("10x source measurements must be finite and nonnegative")
        values = sparse.csc_matrix((data, matrix["indices"][:], matrix["indptr"][:]), shape=shape).T.tocsr()
    assays = {}
    for output, feature_type in (("rna", "Gene Expression"), ("protein", "Antibody Capture")):
        positions = [i for i, value in enumerate(kinds) if value == feature_type]
        feature_ids = checked_ids([ids[i] for i in positions], f"{output} feature IDs")
        assays[output] = ad.AnnData(values[:, positions].copy(), obs=pd.DataFrame(index=list(cells)),
            var=pd.DataFrame({"source_name": [names[i] for i in positions], "feature_type": feature_type}, index=list(feature_ids)))
    return assays, {"source": str(Path(path).resolve()), "cells": len(cells),
        "rna_features": assays["rna"].n_vars, "protein_features": assays["protein"].n_vars,
        "other_feature_types": sorted(set(kinds) - {"Gene Expression", "Antibody Capture"}),
        "estimated_working_bytes": estimate, "pairing": "same original 10x barcode axis",
        "claim": "original measured counts; no independent spatial or biological accuracy claim"}


def prepare_assay_control(source, output, *, query_cells, memory_gib=4):
    """Prepare an explicitly nonspatial, query-in-reference paired assay control."""
    from .workflow import write_json
    root = Path(output).resolve()
    if root.exists() or not root.parent.is_dir():
        raise ContractError("control output must be new and have an existing parent")
    if not isinstance(query_cells, int) or isinstance(query_cells, bool) or query_cells < 1:
        raise ContractError("query_cells must be a positive integer")
    assays, info = read_paired_10x(source, memory_gib=memory_gib)
    rna, protein = assays["rna"], assays["protein"]
    if query_cells > rna.n_obs:
        raise ContractError("query count exceeds source cells")
    root.mkdir()
    try:
        for name, original in assays.items():
            path = root / f"reference_{name}.h5ad"
            original.write_h5ad(path)
            written = ad.read_h5ad(path)
            if (written.obs_names.tolist() != original.obs_names.tolist()
                    or written.var_names.tolist() != original.var_names.tolist()
                    or (written.X != original.X).nnz):
                raise ContractError("written assay differs from original source values or axes")
        query = rna[:query_cells].copy()
        query.obs_names = [f"assay_query:{i}" for i in range(query_cells)]
        query.write_h5ad(root / "query_rna.h5ad")
        evaluator = root / "evaluator"
        evaluator.mkdir()
        observed = protein[:query_cells].copy()
        observed.obs_names = query.obs_names.copy()
        observed.write_h5ad(evaluator / "observed_protein.h5ad")
        write_json(evaluator / "identity_truth.json", dict(zip(query.obs_names, rna.obs_names[:query_cells])))
        budget = {"memory_gib": memory_gib, "disk_gib": 0.1, "threads": 1, "timeout_seconds": 600, "max_output_gib": 2}
        write_json(root / "mapping.json", {"schema_version": 1, "task": "cell_unique", "method": "cosine",
            "spatial": "query_rna.h5ad", "reference": "reference_rna.h5ad", "paired_modalities": {"protein": "reference_protein.h5ad"},
            "output": "mapping_cosine", "budget": budget})
        write_json(root / "evaluate.json", {"schema_version": 1, "cases": [{"case_id": "rna_protein_self_control",
            "dataset_id": "10x_paired_assay_control", "run_directory": "mapping_cosine",
            "identity_truth": "evaluator/identity_truth.json", "modality_truth": {"protein": {
                "observed": "evaluator/observed_protein.h5ad", "evidence": "paired_measured_modality"}}}]})
        report = dict(info, status="completed", query_cells=query_cells, query_in_reference=True,
            query_feature_copy=True, complete_original_count_and_axis_roundtrip=True,
            spatial_coordinates_invented=False, query_selection="explicit first source rows; full reference retained",
            claim="nonspatial paired-assay self-control; not independent prediction accuracy")
        write_json(root / "result.json", report)
        return report
    except Exception as exc:
        write_json(root / "failure.json", {"status": "failed", "error_type": type(exc).__name__, "message": str(exc)})
        raise


if __name__ == "__main__":
    import argparse
    import json
    parser = argparse.ArgumentParser(description="Prepare a nonspatial 10x RNA/protein assay self-control")
    parser.add_argument("source")
    parser.add_argument("output")
    parser.add_argument("--query-cells", type=int, required=True)
    parser.add_argument("--memory-gib", type=float, default=4)
    args = parser.parse_args()
    print(json.dumps(prepare_assay_control(args.source, args.output, query_cells=args.query_cells, memory_gib=args.memory_gib), indent=2))
