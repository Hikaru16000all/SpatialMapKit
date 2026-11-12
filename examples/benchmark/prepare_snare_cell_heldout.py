"""Prepare a deterministic cell-held-out RNA-to-ATAC transfer benchmark.

This is a within-source cell-held-out assay prediction example. It does not
represent donor/animal-held-out biological generalization or spatial mapping.
The ATAC peak registry is the fixed registry shipped in the existing source
matrices; peak calling is not repeated on the training cells.
"""
import argparse
import json
from pathlib import Path
import shutil
import time

import anndata as ad
import numpy as np
import pandas as pd
import psutil
from scipy import sparse

from spatialmapkit import __version__
from spatialmapkit.data import matrix_storage
from spatialmapkit.errors import ContractError, ResourceLimit
from spatialmapkit.workflow import code_identity


def _write_json(path, value):
    path.write_text(json.dumps(value, indent=2, ensure_ascii=False, allow_nan=False) + "\n",
                    encoding="utf-8")


def _minimal_subset(source, ids, *, modality, partition, manifest_path):
    index = {cell_id: row for row, cell_id in enumerate(source.obs_names)}
    rows = np.asarray([index[cell_id] for cell_id in ids], dtype=np.int64)
    matrix = source.X[rows, :].tocsr()
    if not np.isfinite(matrix.data).all() or (matrix.data < 0).any():
        raise ContractError(f"{modality} {partition} contains nonfinite or negative counts")
    result = ad.AnnData(X=matrix,
        obs=pd.DataFrame(index=pd.Index(ids, name="cell_id")),
        var=pd.DataFrame(index=source.var_names.copy()))
    result.uns["spatialmapkit_cell_heldout_split"] = {
        "schema_version": 1, "split_manifest": str(manifest_path),
        "partition": partition, "modality": modality,
        "heldout_unit": "cell barcode", "biological_group_generalization": False,
    }
    return result


def prepare(rna_path, atac_path, output_directory, run_directory, *, seed=20261112,
            test_fraction=0.05, memory_mib=8192):
    start = time.monotonic()
    rna_path, atac_path, output_directory, run_directory = map(
        lambda value: Path(value).resolve(),
        (rna_path, atac_path, output_directory, run_directory))
    if (not rna_path.is_file() or not atac_path.is_file()
            or output_directory.exists() or run_directory.exists()
            or not output_directory.parent.is_dir() or not run_directory.parent.is_dir()):
        raise ContractError("paired source files and new output/run paths under existing parents are required")
    if output_directory == run_directory or output_directory in run_directory.parents or run_directory in output_directory.parents:
        raise ContractError("prepared data and mapping outputs must use separate directories")
    if not isinstance(seed, int) or isinstance(seed, bool) or not 0 <= seed < 2**32:
        raise ContractError("seed must be a nonnegative 32-bit integer")
    if not isinstance(test_fraction, (int, float)) or isinstance(test_fraction, bool) or not 0.05 <= test_fraction <= 0.5:
        raise ContractError("test_fraction must be between 0.05 and 0.5")
    if not isinstance(memory_mib, int) or isinstance(memory_mib, bool) or memory_mib < 1024:
        raise ContractError("memory_mib must be at least 1024")

    estimate = matrix_storage(rna_path)["working_bytes"] + matrix_storage(atac_path)["working_bytes"]
    estimate = int(estimate * 3 + 512 * 1024**2)
    available_memory = int(psutil.virtual_memory().available)
    if estimate > min(memory_mib * 1024**2, available_memory):
        raise ResourceLimit("paired source and partition copies exceed the declared working-memory budget")
    if shutil.disk_usage(output_directory.parent).free < estimate:
        raise ResourceLimit("insufficient free disk for paired source partitions")

    rna = ad.read_h5ad(rna_path)
    atac = ad.read_h5ad(atac_path)
    try:
        for label, data in (("RNA", rna), ("ATAC", atac)):
            if (not sparse.issparse(data.X) or data.X.ndim != 2
                    or data.obs_names.has_duplicates or data.var_names.has_duplicates):
                raise ContractError(f"{label} must have sparse counts and unique cell/feature IDs")
        if set(rna.obs_names) != set(atac.obs_names):
            raise ContractError("paired RNA/ATAC cell barcode sets differ")
        if not set(rna.obs_names).issubset(set(atac.obs_names)):
            raise ContractError("paired RNA/ATAC alignment failed")
        cell_ids = sorted(str(value) for value in rna.obs_names)
        if len(cell_ids) < 10:
            raise ContractError("at least ten paired cells are required for a held-out assay case")
        test_count = max(1, int(round(len(cell_ids) * float(test_fraction))))
        if test_count >= len(cell_ids) - 1:
            raise ContractError("split must retain more training than test cells")
        permutation = np.random.default_rng(seed).permutation(len(cell_ids))
        test_ids = sorted(cell_ids[index] for index in permutation[:test_count])
        test_set = set(test_ids)
        train_ids = [cell_id for cell_id in cell_ids if cell_id not in test_set]
        if set(train_ids) & test_set or set(train_ids) | test_set != set(cell_ids):
            raise ContractError("cell split failed disjoint complete-axis accounting")

        output_directory.mkdir()
        run_directory.mkdir()
        manifest_path = output_directory / "split_manifest.json"
        manifest = {
            "schema_version": 1, "split_kind": "random_cell_holdout_within_source",
            "seed": seed, "test_fraction": float(test_fraction), "numpy_version": np.__version__,
            "source_rna": str(rna_path), "source_atac": str(atac_path),
            "code_version": code_identity(), "toolkit_version": __version__,
            "cells_total": len(cell_ids), "cells_train": len(train_ids), "cells_test": len(test_ids),
            "train_cell_ids": train_ids, "test_cell_ids": test_ids,
            "rna_features_fixed": int(rna.n_vars), "atac_features_fixed": int(atac.n_vars),
            "feature_registry_policy": "original study-wide features retained; not reselected or called using train cells",
            "biological_group_metadata_available": False,
            "generalization_claim": "cell-held-out within the existing pooled source only; no donor, animal, section or spatial generalization claim",
            "prediction_truth_separation": "test ATAC is stored only under evaluator/ and is never referenced by a mapping config",
        }
        _write_json(manifest_path, manifest)

        evaluator_dir = output_directory / "evaluator"
        evaluator_dir.mkdir()
        artifacts = {}
        sources = {"rna": rna, "atac": atac}
        for modality, source in sources.items():
            for partition, ids in (("train", train_ids), ("test", test_ids)):
                if modality == "atac" and partition == "test":
                    destination = evaluator_dir / "observed_test_atac.h5ad"
                else:
                    destination = output_directory / f"{partition}_{modality}.h5ad"
                subset = _minimal_subset(source, ids, modality=modality,
                                         partition=partition, manifest_path=manifest_path)
                subset_nnz = int(subset.X.nnz)
                subset.write_h5ad(destination)
                reread = ad.read_h5ad(destination)
                try:
                    expected = subset.X.tocsr()
                    actual = reread.X.tocsr()
                    if (reread.obs_names.tolist() != ids
                            or reread.var_names.tolist() != source.var_names.tolist()
                            or actual.shape != expected.shape
                            or (actual != expected).nnz):
                        raise ContractError(f"written {modality} {partition} differs from its source rows/axes")
                finally:
                    del subset
                artifacts[f"{partition}_{modality}"] = {
                    "path": str(destination), "cells": len(ids), "features": int(source.n_vars),
                    "nnz": subset_nnz,
                    "evaluator_only": modality == "atac" and partition == "test",
                }

        for method in ("cosine", "pearson"):
            config = {
                "schema_version": 1, "task": "cell_unique", "method": method,
                "spatial": str(output_directory / "test_rna.h5ad"),
                "reference": str(output_directory / "train_rna.h5ad"),
                "paired_modalities": {"atac": str(output_directory / "train_atac.h5ad")},
                "output": str(run_directory / method),
                "budget": {"memory_gib": 8, "disk_gib": 2, "threads": 1,
                           "timeout_seconds": 1800, "max_output_gib": 8},
            }
            _write_json(output_directory / f"mapping_{method}.json", config)
        eval_manifest = {"schema_version": 1, "cases": []}
        observed = str(evaluator_dir / "observed_test_atac.h5ad")
        for method in ("cosine", "pearson"):
            eval_manifest["cases"].append({
                "case_id": f"{method}_cell_heldout", "dataset_id": "GSE126074_adult_mouse_cortex_cell_heldout_v1",
                "run_directory": str(run_directory / method),
                "modality_truth": {"atac": {"observed": observed,
                    "evidence": "paired_measured_modality", "memory_mib": 8192, "block_features": 64}},
            })
        _write_json(output_directory / "evaluate.json", eval_manifest)
        audit = {
            "status": "prepared", "split_manifest": str(manifest_path), "artifacts": artifacts,
            "cell_id_overlap_train_test": 0, "cell_id_union_matches_source": True,
            "prediction_configs_reference_test_atac": False,
            "estimated_working_bytes": estimate, "memory_budget_mib": memory_mib,
            "available_memory_bytes_at_preflight": available_memory,
            "preparation_seconds": time.monotonic() - start,
            "limitations": manifest["generalization_claim"],
        }
        _write_json(output_directory / "preparation_audit.json", audit)
        return audit
    finally:
        del rna, atac


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("rna", type=Path)
    parser.add_argument("atac", type=Path)
    parser.add_argument("output_directory", type=Path)
    parser.add_argument("run_directory", type=Path)
    parser.add_argument("--seed", type=int, default=20261112)
    parser.add_argument("--test-fraction", type=float, default=0.05)
    parser.add_argument("--memory-mib", type=int, default=8192)
    args = parser.parse_args()
    result = prepare(args.rna, args.atac, args.output_directory, args.run_directory,
                     seed=args.seed, test_fraction=args.test_fraction, memory_mib=args.memory_mib)
    print(json.dumps(result, indent=2, ensure_ascii=False, allow_nan=False))


if __name__ == "__main__":
    main()
