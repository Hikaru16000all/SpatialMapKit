"""Read original 10x paired RNA/antibody counts without replacing measured values."""
from pathlib import Path
import gzip
import re

import anndata as ad
import h5py
import numpy as np
import pandas as pd
from scipy import io, sparse
from threadpoolctl import threadpool_limits

from .errors import ContractError, ResourceLimit
from .matching import checked_ids
from .resources import Budget, preflight


def read_paired_10x(path, *, memory_gib=2):
    """Return full RNA and measured protein matrices sharing their source barcode order."""
    if not isinstance(memory_gib, (int, float)) or isinstance(memory_gib, bool) or not np.isfinite(memory_gib) or memory_gib <= 0:
        raise ContractError("memory_gib must be finite and positive")
    path = Path(path)
    protein_scaling_factor = None
    if path.is_dir():
        paths = [path / name for name in ("matrix.mtx.gz", "features.tsv.gz", "barcodes.tsv.gz")]
        if any(not p.is_file() for p in paths):
            raise ContractError("10x directory must contain matrix.mtx.gz, features.tsv.gz and barcodes.tsv.gz")
        with gzip.open(paths[0], "rt", encoding="utf-8") as stream:
            header = stream.readline().strip().lower()
            if header != "%%matrixmarket matrix coordinate integer general":
                raise ContractError("10x matrix must use integer coordinate Matrix Market format")
            size_line = next((line for line in stream if not line.startswith("%")), "")
            try:
                n_features, n_cells, n_entries = map(int, size_line.split())
            except ValueError as exc:
                raise ContractError("invalid Matrix Market dimensions") from exc
        if min(n_features, n_cells) <= 0 or n_entries < 0:
            raise ContractError("invalid Matrix Market dimensions")
        estimate = n_entries * 64 + (n_features + n_cells) * 256 + 256 * 1024**2
        if estimate > memory_gib * 1024**3:
            raise ResourceLimit("paired 10x input exceeds declared memory estimate")
        with gzip.open(paths[2], "rt", encoding="utf-8") as stream:
            cells = checked_ids([line.rstrip("\r\n") for line in stream], "original barcodes")
        with gzip.open(paths[1], "rt", encoding="utf-8") as stream:
            rows = [line.rstrip("\r\n").split("\t") for line in stream]
        if any(len(row) != 3 for row in rows) or len(rows) != n_features or len(cells) != n_cells:
            raise ContractError("10x feature/barcode files do not match matrix dimensions")
        ids, names, kinds = map(list, zip(*rows))
        with gzip.open(paths[0], "rb") as stream:
            with threadpool_limits(limits=1):
                values = sparse.coo_matrix(io.mmread(stream))
        if values.shape != (n_features, n_cells) or values.nnz != n_entries:
            raise ContractError("Matrix Market content disagrees with declared dimensions")
        if not np.isfinite(values.data).all() or (values.data < 0).any() or not np.equal(values.data, np.floor(values.data)).all():
            raise ContractError("10x source measurements must be finite nonnegative integers")
        values = values.T.tocsr()
        if values.nnz != n_entries:
            raise ContractError("duplicate matrix entries are not supported")
    else:
        with h5py.File(path, "r") as handle:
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
            if "protein_scaling_factor" in handle.attrs:
                protein_scaling_factor = float(handle.attrs["protein_scaling_factor"])
            if shape != (len(ids), len(cells)) or len(ids) != len(names) or len(ids) != len(kinds):
                raise ContractError("10x source matrix and axes disagree")
            data = matrix["data"][:]
            if not np.isfinite(data).all() or (data < 0).any():
                raise ContractError("10x source measurements must be finite and nonnegative")
            values = sparse.csc_matrix((data, matrix["indices"][:], matrix["indptr"][:]), shape=shape).T.tocsr()
    protein_types = {kind for kind in kinds if kind in {"Antibody Capture", "Protein Expression"}}
    if len(protein_types) != 1:
        raise ContractError("paired source must declare exactly one supported protein feature type")
    protein_type = next(iter(protein_types))
    assays = {}
    for output, feature_type in (("rna", "Gene Expression"), ("protein", protein_type)):
        positions = [i for i, value in enumerate(kinds) if value == feature_type]
        feature_ids = checked_ids([ids[i] for i in positions], f"{output} feature IDs")
        assays[output] = ad.AnnData(values[:, positions].copy(), obs=pd.DataFrame(index=list(cells)),
            var=pd.DataFrame({"source_name": [names[i] for i in positions], "feature_type": feature_type}, index=list(feature_ids)))
    protein_semantics = ("scaled_mean_protein_intensity" if protein_type == "Protein Expression"
                         else "antibody_capture_counts")
    return assays, {"source": str(Path(path).resolve()), "cells": len(cells),
        "rna_features": assays["rna"].n_vars, "protein_features": assays["protein"].n_vars,
        "protein_feature_type": protein_type, "protein_value_semantics": protein_semantics,
        "protein_scaling_factor": protein_scaling_factor,
        "other_feature_types": sorted(set(kinds) - {"Gene Expression", protein_type}),
        "estimated_working_bytes": estimate, "pairing": "same original 10x barcode axis",
        "claim": "original measured RNA and protein values; no independent spatial or biological accuracy claim"}


def prepare_paired_reference(source, output, *, memory_gib=2):
    """Write complete RNA/protein reference axes and check every stored value."""
    from .workflow import code_identity, write_json
    root = Path(output).resolve()
    if root.exists() or not root.parent.is_dir():
        raise ContractError("reference output must be new and have an existing parent")
    assays, info = read_paired_10x(source, memory_gib=memory_gib)
    root.mkdir()
    try:
        for name, original in assays.items():
            path = root / f"reference_{name}.h5ad"
            original.write_h5ad(path)
            written = ad.read_h5ad(path)
            if (written.obs_names.tolist() != original.obs_names.tolist() or
                    written.var_names.tolist() != original.var_names.tolist() or
                    (written.X != original.X).nnz):
                raise ContractError(f"written {name} differs from source values or axes")
        result = dict(info, status="completed", operation="prepare_paired_reference",
                      code_version=code_identity(), complete_value_and_axis_roundtrip=True,
                      spatial_or_donor_pairing_verified=False)
        write_json(root / "result.json", result)
        return result
    except Exception as exc:
        write_json(root / "failure.json", {"status": "failed", "error_type": type(exc).__name__, "message": str(exc)})
        raise


def inspect_10x_multiome_source(source):
    """Read 10x axes and estimate paired RNA/ATAC import without loading counts."""
    source = Path(source).resolve(strict=True)
    with h5py.File(source, "r") as handle:
        matrix = handle["matrix"]
        shape = tuple(int(value) for value in matrix["shape"][:])
        nnz = int(matrix["data"].size)
        feature_types = matrix["features"]["feature_type"].asstr()[:].tolist()
    rna_features = feature_types.count("Gene Expression")
    atac_features = feature_types.count("Peaks")
    if len(shape) != 2 or rna_features < 1 or atac_features < 1:
        raise ContractError("10x source must contain a 2D matrix with Gene Expression and Peaks")
    if shape[0] != len(feature_types):
        raise ContractError("10x source matrix and feature axis disagree")
    return {"source": str(source), "source_bytes": source.stat().st_size,
        "cells": shape[1], "rna_features": rna_features, "atac_features": atac_features,
        "source_nonzero_values": nnz,
        "estimated_working_bytes": nnz * 64 + sum(shape) * 256 + 256 * 1024**2,
        "estimated_output_bytes": nnz * 16 + sum(shape) * 64 + 256 * 1024**2}


def prepare_10x_multiome_reference(source, output, *, memory_gib=16,
                                   disk_gib=1, max_output_gib=8):
    """Split a 10x RNA+Peaks matrix into exact, paired reference H5ADs."""
    from .workflow import write_json
    source = Path(source).resolve(strict=True)
    root = Path(output).resolve()
    if root.exists() or not root.parent.is_dir():
        raise ContractError("multiome output must be new and have an existing parent")
    if (not isinstance(memory_gib, (int, float)) or isinstance(memory_gib, bool)
            or not np.isfinite(memory_gib) or memory_gib <= 0):
        raise ContractError("memory_gib must be finite and positive")
    if (not isinstance(disk_gib, (int, float)) or isinstance(disk_gib, bool)
            or not np.isfinite(disk_gib) or disk_gib <= 0
            or not isinstance(max_output_gib, (int, float)) or isinstance(max_output_gib, bool)
            or not np.isfinite(max_output_gib) or max_output_gib <= 0):
        raise ContractError("disk_gib and max_output_gib must be finite and positive")

    root.mkdir()
    try:
        with h5py.File(source, "r") as handle:
            matrix = handle["matrix"]
            shape = tuple(int(value) for value in matrix["shape"][:])
            nnz = int(matrix["data"].size)
            estimate = nnz * 64 + sum(shape) * 256 + 256 * 1024**2
            output_estimate = nnz * 16 + sum(shape) * 64 + 256 * 1024**2
            budget = Budget(memory_gib=memory_gib, disk_gib=disk_gib,
                max_output_gib=max_output_gib, threads=1, timeout_seconds=3600)
            resources = preflight(estimate, budget, root.parent)
            free_bytes = resources["free_disk_bytes"]
            if output_estimate > max_output_gib * 1024**3:
                raise ResourceLimit("10x multiome output exceeds declared maximum output size")
            if free_bytes < output_estimate + disk_gib * 1024**3:
                raise ResourceLimit("insufficient free disk for projected H5ADs and declared reserve")
            cells = checked_ids(matrix["barcodes"].asstr()[:].tolist(), "multiome barcodes")
            features = matrix["features"]
            ids = features["id"].asstr()[:].tolist()
            names = features["name"].asstr()[:].tolist()
            kinds = features["feature_type"].asstr()[:].tolist()
            if shape != (len(ids), len(cells)) or len(ids) != len(names) or len(ids) != len(kinds):
                raise ContractError("10x multiome source matrix and axes disagree")
            axes = {}
            for assay, feature_type in (("rna", "Gene Expression"), ("atac", "Peaks")):
                positions = [index for index, value in enumerate(kinds) if value == feature_type]
                if not positions:
                    raise ContractError(f"10x multiome source has no {feature_type} features")
                feature_ids = checked_ids([ids[index] for index in positions], f"{assay} feature IDs")
                axes[assay] = (positions, feature_ids,
                    [names[index] for index in positions])
            data = matrix["data"][:]
            if (not np.isfinite(data).all() or (data < 0).any()
                    or not np.equal(data, np.floor(data)).all()):
                raise ContractError("10x multiome source counts must be finite nonnegative integers")
            values = sparse.csc_matrix((data, matrix["indices"][:], matrix["indptr"][:]),
                                       shape=shape).T.tocsr()

        report = {"status": "preparing", "operation": "prepare_10x_multiome_reference",
            "source": str(source), "source_bytes": source.stat().st_size,
            "cells": len(cells), "rna_features": len(axes["rna"][1]),
            "atac_features": len(axes["atac"][1]), "source_nonzero_values": nnz,
            "estimated_working_bytes": estimate, "estimated_output_bytes": output_estimate,
            "available_disk_bytes_at_preflight": free_bytes,
            "declared_memory_gib": memory_gib, "declared_disk_reserve_gib": disk_gib,
            "declared_max_output_gib": max_output_gib,
            "resource_preflight": resources,
            "same_ordered_barcode_axis": True,
            "assays": {}}
        for assay in ("rna", "atac"):
            positions, feature_ids, feature_names = axes[assay]
            adata = ad.AnnData(values[:, positions].copy(),
                obs=pd.DataFrame(index=list(cells)),
                var=pd.DataFrame({"source_name": feature_names,
                                  "feature_type": "Gene Expression" if assay == "rna" else "Peaks"},
                                 index=list(feature_ids)))
            target = root / f"reference_{assay}.h5ad"
            adata.write_h5ad(target)
            backed = ad.read_h5ad(target, backed="r")
            try:
                if backed.obs_names.tolist() != list(cells) or backed.var_names.tolist() != list(feature_ids):
                    raise ContractError(f"written {assay} barcode or feature axis differs from source")
                for start in range(0, len(cells), 512):
                    stop = min(start + 512, len(cells))
                    actual = sparse.csr_matrix(backed.X[start:stop])
                    expected = adata.X[start:stop]
                    if actual.shape != expected.shape or (actual != expected).nnz:
                        raise ContractError(f"written {assay} counts differ from source values")
            finally:
                backed.file.close()
            report["assays"][assay] = {"path": target.name,
                "features": len(feature_ids), "roundtrip_exact": True,
                "same_ordered_barcodes": True}
        report["output_bytes"] = sum(path.stat().st_size for path in root.glob("*.h5ad"))
        report.update(status="completed", pairing="RNA and Peaks share the full source barcode axis",
            input_claim="original measured paired RNA/ATAC reference counts; no spatial coordinates or truth inferred",
            benchmark_qualification="import and transfer wiring only; source-specific biological admission is separate")
        write_json(root / "result.json", report)
        return report
    except Exception as exc:
        write_json(root / "failure.json", {"status": "failed", "operation": "prepare_10x_multiome_reference",
            "source": str(source), "error_type": type(exc).__name__, "message": str(exc)})
        raise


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


def prepare_assay_holdout(source, output, *, test_fraction=0.1, seed=20261113, memory_gib=4,
                          dataset_id=None, cells_csv=None, mapping_budget=None):
    """Prepare an RNA-to-protein cell holdout with test cells absent from reference."""
    from .workflow import code_identity, write_json
    if (not isinstance(test_fraction, (int, float)) or isinstance(test_fraction, bool)
            or not np.isfinite(test_fraction) or not 0 < test_fraction < 1):
        raise ContractError("test_fraction must be finite and strictly between zero and one")
    if not isinstance(seed, int) or isinstance(seed, bool) or seed < 0:
        raise ContractError("seed must be a nonnegative integer")
    if dataset_id is not None and (not isinstance(dataset_id, str) or not re.fullmatch(r"[A-Za-z0-9_-]+", dataset_id)):
        raise ContractError("dataset_id must contain only letters, numbers, underscores or hyphens")
    if Path(source).is_dir() and dataset_id is None:
        raise ContractError("matrix-directory holdout requires an explicit dataset_id")
    root = Path(output).resolve()
    if root.exists() or not root.parent.is_dir():
        raise ContractError("holdout output must be new and have an existing parent")
    method_budget = {"memory_gib": 8, "disk_gib": 4, "threads": 1,
                     "timeout_seconds": 2400, "max_output_gib": 4}
    if mapping_budget is not None:
        if not isinstance(mapping_budget, dict) or set(mapping_budget) - set(method_budget):
            raise ContractError("mapping_budget must contain only declared resource limit fields")
        method_budget.update(mapping_budget)
    Budget(**method_budget)
    assays, info = read_paired_10x(source, memory_gib=memory_gib)
    coordinates = None
    if cells_csv is not None:
        metadata = pd.read_csv(Path(cells_csv).resolve(), compression="infer",
                               usecols=["cell_id", "x_centroid", "y_centroid"])
        metadata_ids = checked_ids(metadata["cell_id"].astype(str).tolist(), "10x cell metadata IDs")
        source_ids = tuple(assays["rna"].obs_names.tolist())
        if metadata_ids != source_ids:
            raise ContractError("Xenium cells CSV must match the complete ordered HDF5 barcode axis")
        coordinates = metadata[["x_centroid", "y_centroid"]].to_numpy(dtype=np.float64)
        if not np.isfinite(coordinates).all():
            raise ContractError("Xenium cells CSV centroids must be finite")
    n_cells = assays["rna"].n_obs
    n_test = max(1, int(np.ceil(n_cells * test_fraction)))
    n_train = n_cells - n_test
    if n_test >= n_train:
        raise ContractError("test split must leave more training references than query cells")
    rng = np.random.default_rng(seed)
    test_indices = np.sort(rng.choice(n_cells, size=n_test, replace=False))
    train_indices = np.setdiff1d(np.arange(n_cells), test_indices, assume_unique=True)
    query_ids = [f"heldout:{index:06d}" for index in range(n_test)]

    root.mkdir()
    try:
        train_rna = assays["rna"][train_indices].copy()
        train_protein = assays["protein"][train_indices].copy()
        query_rna = assays["rna"][test_indices].copy()
        query_rna.obs_names = query_ids
        if coordinates is not None:
            query_rna.obsm["spatial"] = coordinates[test_indices]
        observed_protein = assays["protein"][test_indices].copy()
        observed_protein.obs_names = query_ids
        for name, adata in (("train_rna", train_rna), ("train_protein", train_protein),
                            ("query_rna", query_rna)):
            path = root / f"{name}.h5ad"
            adata.write_h5ad(path)
            written = ad.read_h5ad(path)
            if (written.obs_names.tolist() != adata.obs_names.tolist()
                    or written.var_names.tolist() != adata.var_names.tolist()
                    or (written.X != adata.X).nnz):
                raise ContractError(f"written {name} differs from prepared original counts or axes")
            written.file.close()

        evaluator = root / "evaluator"
        evaluator.mkdir()
        observed_path = evaluator / "observed_test_protein.h5ad"
        observed_protein.write_h5ad(observed_path)
        check = ad.read_h5ad(observed_path)
        if (check.obs_names.tolist() != query_ids or check.var_names.tolist() != assays["protein"].var_names.tolist()
                or (check.X != observed_protein.X).nnz):
            raise ContractError("written evaluator protein differs from original held-out assay")
        check.file.close()
        split_version = root.name.removeprefix("pbmc_protein_holdout_")
        if dataset_id is None:
            dataset_id = f"pbmc_10k_protein_random_cell_holdout_{split_version}"
            campaign_name = f"pbmc_protein_holdout_campaign_{split_version}"
            evaluation_name = f"pbmc_protein_holdout_evaluation_{split_version}"
        else:
            campaign_name = f"{dataset_id}_campaign"
            evaluation_name = f"{dataset_id}_evaluation"
        for method in ("cosine", "pearson"):
            config = {"schema_version": 1, "task": "cell_unique", "method": method,
                "spatial": "query_rna.h5ad", "reference": "train_rna.h5ad",
                "paired_modalities": {"protein": "train_protein.h5ad"}, "output": method,
                "budget": dict(method_budget)}
            write_json(root / f"mapping_{method}.json", config)
        cases = [{"case_id": method, "dataset_id": dataset_id,
                  "config": f"mapping_{method}.json"} for method in ("cosine", "pearson")]
        campaign_timeout = 2 * method_budget["timeout_seconds"] + 600
        campaign_output = 2 * method_budget["max_output_gib"] + 0.5
        write_json(root / "campaign_run.json", {"schema_version": 1, "total_timeout_seconds": campaign_timeout,
                                                "cases": cases})
        write_json(root / "campaign_run_operation.json", {"schema_version": 1,
            "manifest": "campaign_run.json", "output": f"../../outputs/{campaign_name}",
            "budget": {"memory_gib": method_budget["memory_gib"] + 1,
                       "disk_gib": method_budget["disk_gib"], "threads": method_budget["threads"],
                       "timeout_seconds": campaign_timeout + 60,
                       "max_output_gib": campaign_output}})
        evaluations = []
        for method in ("cosine", "pearson"):
            evaluations.append({"case_id": method, "dataset_id": dataset_id,
                "run_directory": f"../../outputs/{campaign_name}/{method}",
                "modality_truth": {"protein": {"observed": "evaluator/observed_test_protein.h5ad",
                                                 "evidence": "paired_measured_modality",
                                                 "memory_mib": 1024, "block_features": 17}}})
        write_json(root / "campaign_evaluate.json", {"schema_version": 1, "cases": evaluations})
        write_json(root / "campaign_evaluate_operation.json", {"schema_version": 1,
            "manifest": "campaign_evaluate.json", "output": f"../../outputs/{evaluation_name}",
            "budget": {"memory_gib": 2, "disk_gib": 1, "threads": 1,
                       "timeout_seconds": 3600, "max_output_gib": 2}})
        split_kind = ("random_cell_holdout_within_one_spatial_assay" if coordinates is not None
                      else "random_cell_holdout_within_one_paired_assay")
        generalization_claim = ("random cell holdout within one spatially measured specimen; no donor, animal, "
                                "region-heldout or cross-study generalization claim" if coordinates is not None else
                                "random cell holdout within one nonspatial source; no donor, animal, spatial or cross-study generalization claim")
        split = {"schema_version": 1, "code_version": code_identity(), "split_kind": split_kind,
            "seed": seed, "test_fraction_requested": float(test_fraction), "cells_total": n_cells,
            "cells_train": n_train, "cells_test": n_test, "rna_features": assays["rna"].n_vars,
            "protein_features": assays["protein"].n_vars, "query_cells_in_reference": False,
            "test_protein_location": "evaluator/observed_test_protein.h5ad",
            "query_source_ids_exposed_to_methods": False,
            "identity_evaluation": "not_applicable because each query's source identity is excluded from the reference candidate pool",
            "biological_group_metadata_available": False,
            "spatial_coordinates_imported": coordinates is not None,
            "generalization_claim": generalization_claim,
            "feature_policy": "all source RNA and protein features retained; no test-derived feature selection"}
        write_json(root / "split_manifest.json", split)
        report = {**info, "status": "prepared", "code_version": code_identity(),
            "dataset_id": dataset_id, "seed": seed,
            "cells_train": n_train, "cells_test": n_test, "query_cells_in_reference": False,
            "protein_truth_separated": True, "identity_evaluation": "not_applicable",
            "spatial_coordinates_imported": coordinates is not None,
            "claim": split["generalization_claim"]}
        write_json(root / "result.json", report)
        return report
    except Exception as exc:
        write_json(root / "failure.json", {"status": "failed", "error_type": type(exc).__name__,
                                            "message": str(exc)})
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
