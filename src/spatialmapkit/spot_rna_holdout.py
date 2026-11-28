"""Freeze disjoint spatial-spot RNA features for post-assignment evaluation."""
import argparse
import json
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
from scipy import sparse

from .errors import ContractError
from .resources import Budget, preflight
from .workflow import code_identity, write_json


def load_spot_rna_holdout_config(path):
    path = Path(path).resolve()
    try:
        config = json.loads(path.read_text(encoding="utf-8-sig"))
    except Exception as exc:
        raise ContractError(f"invalid spot RNA holdout config: {exc}") from exc
    required = {"schema_version", "dataset_id", "spatial", "reference", "capacity_file",
                "capacity_dataset_id", "capacity_slice_id", "capacity_split_id", "feature_seed",
                "holdout_fraction", "output", "budget"}
    optional = {"reference_cell_type_column"}
    if (not isinstance(config, dict) or not required.issubset(config)
            or set(config) - required - optional or config.get("schema_version") != 1):
        raise ContractError("spot RNA holdout config has missing/unknown fields or unsupported schema")
    for key in ("dataset_id", "capacity_dataset_id", "capacity_slice_id", "capacity_split_id"):
        if not isinstance(config[key], str) or not config[key].strip():
            raise ContractError(f"{key} must be a nonempty string")
    for key in ("spatial", "reference", "capacity_file", "output"):
        if not isinstance(config[key], str) or not config[key].strip():
            raise ContractError(f"{key} must be a nonempty path")
        config[key] = str((path.parent / config[key]).resolve())
    if type(config["feature_seed"]) is not int or config["feature_seed"] < 0:
        raise ContractError("feature_seed must be a nonnegative integer")
    fraction = config["holdout_fraction"]
    if not isinstance(fraction, (int, float)) or isinstance(fraction, bool) or not 0 < fraction < 1:
        raise ContractError("holdout_fraction must be strictly between zero and one")
    if not isinstance(config["budget"], dict):
        raise ContractError("budget must be an object")
    annotation = config.get("reference_cell_type_column")
    if annotation is not None and (not isinstance(annotation, str) or not annotation.strip()):
        raise ContractError("reference_cell_type_column must be a nonempty string when declared")
    try:
        Budget(**config["budget"])
    except (TypeError, ValueError) as exc:
        raise ContractError(f"invalid spot RNA holdout budget: {exc}") from exc
    return config


def _exact(left, right):
    left = sparse.csr_matrix(left)
    right = sparse.csr_matrix(right)
    if left.shape != right.shape:
        return False
    difference = left - right
    difference.eliminate_zeros()
    return difference.nnz == 0


def inspect_spot_rna_holdout(config):
    spatial_path, reference_path = Path(config["spatial"]), Path(config["reference"])
    capacity_path, output = Path(config["capacity_file"]), Path(config["output"])
    if (any(not path.is_file() for path in (spatial_path, reference_path, capacity_path))
            or output.exists() or not output.parent.is_dir()):
        raise ContractError("spatial/reference H5ADs and capacity CSV must exist; output must be new under an existing parent")
    source_bytes = sum(path.stat().st_size for path in (spatial_path, reference_path, capacity_path))
    # Account for sparse materialization, round-trip verification and compressed outputs.
    estimated_working_bytes = source_bytes * 8 + 512 * 1024**2
    resources = preflight(estimated_working_bytes, Budget(**config["budget"]), output.parent)
    estimated_output_bytes = max(64 * 1024**2, (source_bytes - capacity_path.stat().st_size) * 2)
    if estimated_output_bytes > config["budget"]["max_output_gib"] * 1024**3:
        raise ContractError("spot RNA holdout output estimate exceeds max_output_gib")
    annotation = config.get("reference_cell_type_column")
    if annotation is not None:
        reference = ad.read_h5ad(reference_path, backed="r")
        try:
            if annotation not in reference.obs:
                raise ContractError(f"reference annotation column {annotation!r} is absent")
            if reference.obs[annotation].isna().any():
                raise ContractError(f"reference annotation column {annotation!r} contains missing values")
        finally:
            reference.file.close()
    return {"operation": "spot_rna_holdout_prepare", "source_file_bytes": source_bytes,
            "estimated_working_bytes": estimated_working_bytes,
            "estimated_output_bytes": estimated_output_bytes, **resources}


def prepare_spot_rna_holdout(config):
    inspection = inspect_spot_rna_holdout(config)
    spatial = ad.read_h5ad(config["spatial"], backed="r")
    reference = ad.read_h5ad(config["reference"], backed="r")
    output = Path(config["output"])
    annotation = config.get("reference_cell_type_column")
    try:
        spatial_ids = spatial.obs_names.astype(str).tolist()
        reference_ids = reference.obs_names.astype(str).tolist()
        spatial_features = spatial.var_names.astype(str).tolist()
        reference_features = reference.var_names.astype(str).tolist()
        for values, label in ((spatial_ids, "spatial IDs"), (reference_ids, "reference IDs"),
                              (spatial_features, "spatial feature IDs"),
                              (reference_features, "reference feature IDs")):
            if not values or any(not value for value in values) or len(set(values)) != len(values):
                raise ContractError(f"{label} must be nonempty, unique and nonempty strings")
        if set(spatial_ids).intersection(reference_ids):
            raise ContractError("spatial spot IDs and reference cell IDs must be disjoint")
        shared_features = sorted(set(spatial_features).intersection(reference_features))
        if len(shared_features) < 3:
            raise ContractError("at least three exact shared feature IDs are required")
        rng = np.random.default_rng(config["feature_seed"])
        held_count = int(len(shared_features) * config["holdout_fraction"])
        if held_count < 1 or len(shared_features) - held_count < 2:
            raise ContractError("matching and held-out feature domains are too small")
        heldout_set = {shared_features[index] for index in rng.permutation(len(shared_features))[:held_count]}
        matching_features = [feature for feature in shared_features if feature not in heldout_set]
        heldout_features = [feature for feature in shared_features if feature in heldout_set]
        spatial_feature_positions = {feature: index for index, feature in enumerate(spatial_features)}
        reference_feature_positions = {feature: index for index, feature in enumerate(reference_features)}
        matching_spatial_positions = [spatial_feature_positions[name] for name in matching_features]
        matching_reference_positions = [reference_feature_positions[name] for name in matching_features]
        heldout_spatial_positions = [spatial_feature_positions[name] for name in heldout_features]
        heldout_reference_positions = [reference_feature_positions[name] for name in heldout_features]

        capacities = pd.read_csv(config["capacity_file"], dtype={"spot_id": str})
        required_columns = {"dataset_id", "slice_id", "split_id", "spot_id", "cell_count", "capacity_source"}
        if not required_columns.issubset(capacities.columns):
            raise ContractError("capacity CSV lacks dataset/slice/split/spot/count/provenance columns")
        selected = capacities.loc[
            (capacities["dataset_id"].astype(str) == config["capacity_dataset_id"])
            & (capacities["slice_id"].astype(str) == config["capacity_slice_id"])
            & (capacities["split_id"].astype(str) == config["capacity_split_id"])
        ].copy()
        selected_ids = selected["spot_id"].astype(str).tolist()
        if (len(selected_ids) != len(set(selected_ids)) or set(selected_ids) != set(spatial_ids)
                or len(selected_ids) != len(spatial_ids)):
            raise ContractError("selected capacity rows must cover every spatial spot exactly once")
        source_names = selected["capacity_source"].dropna().astype(str).unique().tolist()
        if len(source_names) != 1 or not source_names[0].strip() or "truth" in source_names[0].casefold():
            raise ContractError("capacity source must be one explicit non-truth provenance")
        counts = pd.to_numeric(selected["cell_count"], errors="coerce").to_numpy(dtype=float)
        if (not np.isfinite(counts).all() or (counts < 0).any()
                or not np.equal(counts, np.floor(counts)).all()):
            raise ContractError("spot capacities must be finite nonnegative integers")
        selected.index = selected["spot_id"].astype(str)
        selected = selected.loc[spatial_ids].reset_index(drop=True)
        capacities_in_order = selected["cell_count"].astype(int).tolist()
        if sum(capacities_in_order) > reference.n_obs:
            raise ContractError("total registered spot capacity exceeds the reference-cell pool")
        if "spatial" not in spatial.obsm:
            raise ContractError("spatial query H5AD must retain its source spot coordinates")
        coordinates = np.asarray(spatial.obsm["spatial"])
        if coordinates.shape[0] != len(spatial_ids) or not np.isfinite(coordinates).all():
            raise ContractError("spatial coordinates must be finite and align with every spot ID")
        if len(spatial_ids) != spatial.n_obs or len(reference_ids) != reference.n_obs:
            raise ContractError("H5AD axes changed during preflight")

        output.mkdir()
        mapping_dir = output / "mapping_inputs"
        paired_dir = output / "paired_reference"
        evaluator_dir = output / "evaluator_only"
        mapping_dir.mkdir()
        paired_dir.mkdir()
        evaluator_dir.mkdir()

        provenance = {"schema_version": 1, "dataset_id": config["dataset_id"],
            "split_id": f"{config['dataset_id']}_rna_features_seed{config['feature_seed']}",
            "feature_seed": config["feature_seed"], "holdout_fraction": config["holdout_fraction"],
            "matching_features": matching_features, "heldout_features": heldout_features,
            "claim": "matching features are mapping inputs; held-out spatial measurements are evaluator-only"}

        def save_subset(source, row_ids, feature_positions, feature_ids, destination, *, role, spatial_query=False):
            selected_data = source[:, feature_positions].to_memory()
            if selected_data.shape != (len(row_ids), len(feature_ids)):
                raise ContractError(f"selected matrix dimensions disagree for {role}")
            matrix = sparse.csr_matrix(selected_data.X)
            if (not np.isfinite(matrix.data).all() or (matrix.data < 0).any()
                    or not np.equal(matrix.data, np.floor(matrix.data)).all()):
                raise ContractError(f"{role} values must be finite nonnegative integers")
            if spatial_query and (matrix.sum(axis=1).A1 <= 0).any():
                raise ContractError("at least one complete spatial query spot has zero counts on matching features")
            obs = pd.DataFrame(index=pd.Index(row_ids, name="spot_id" if spatial_query else "reference_id"))
            if not spatial_query and annotation is not None:
                obs[annotation] = source.obs[annotation].astype(str).to_numpy(copy=True)
            var = source.var.iloc[feature_positions].copy()
            obsm = {"spatial": coordinates.copy()} if spatial_query else {}
            result = ad.AnnData(X=matrix, obs=obs, var=var, obsm=obsm)
            result.uns["spatialmapkit_feature_split"] = dict(provenance,
                role=role, mapping_input_forbidden=(role == "evaluator_only_spatial_rna"),
                transfer_after_assignment_only=(role == "paired_reference_rna_transfer_only"))
            result.write_h5ad(destination, compression="gzip")
            selected_data.file.close() if getattr(selected_data, "isbacked", False) else None
            written = ad.read_h5ad(destination, backed="r")
            try:
                if written.obs_names.astype(str).tolist() != row_ids or written.var_names.astype(str).tolist() != feature_ids:
                    raise ContractError(f"saved axes changed for {role}")
                if not spatial_query and annotation is not None:
                    source_labels = source.obs[annotation].astype(str).tolist()
                    if written.obs[annotation].astype(str).tolist() != source_labels:
                        raise ContractError(f"saved cell-type annotation differs from source for {role}")
                for start in range(0, len(row_ids), 256):
                    stop = min(start + 256, len(row_ids))
                    # ``selected_data`` already contains the full selected source
                    # matrix in memory. Re-reading the backed source here forces
                    # repeated sparse feature gathers for every row block.
                    expected = matrix[start:stop, :]
                    actual = written[start:stop, :].to_memory().X
                    if not _exact(expected, actual):
                        raise ContractError(f"saved values differ from source rows for {role}")
                if spatial_query and not np.array_equal(written.obsm["spatial"], coordinates):
                    raise ContractError("saved evaluator or mapping coordinates differ from the source")
            finally:
                written.file.close()
            return int(matrix.nnz)

        query_nnz = save_subset(spatial, spatial_ids, matching_spatial_positions, matching_features,
            mapping_dir / "spatial_rna.h5ad", role="mapping_input_spatial_rna", spatial_query=True)
        reference_nnz = save_subset(reference, reference_ids, matching_reference_positions, matching_features,
            mapping_dir / "reference_rna.h5ad", role="mapping_input_reference_rna")
        paired_nnz = save_subset(reference, reference_ids, heldout_reference_positions, heldout_features,
            paired_dir / "reference_rna_holdout.h5ad", role="paired_reference_rna_transfer_only")
        evaluator_nnz = save_subset(spatial, spatial_ids, heldout_spatial_positions, heldout_features,
            evaluator_dir / "spatial_rna_holdout.h5ad", role="evaluator_only_spatial_rna", spatial_query=True)
        capacity_path = mapping_dir / "capacity.csv"
        selected.to_csv(capacity_path, index=False)
        manifest = {"status": "completed", "operation": "spot_rna_holdout_prepare",
            "code_version": code_identity(), **provenance, "spatial_ids": spatial_ids,
            "reference_cell_type_column": annotation,
            "reference_ids": reference_ids, "spatial_spots": len(spatial_ids),
            "reference_cells": len(reference_ids), "capacity_source": source_names[0],
            "capacities": capacities_in_order, "total_capacity": int(sum(capacities_in_order)),
            "mapping_features": len(matching_features), "heldout_features_count": len(heldout_features),
            "mapping_input_nnz": {"spatial": query_nnz, "reference": reference_nnz},
            "post_assignment_transfer_nnz": paired_nnz, "evaluator_only_nnz": evaluator_nnz,
            "mapping_truth_separated": True, "identity_truth": False,
            "files": {"spatial": str(mapping_dir / "spatial_rna.h5ad"),
                "reference": str(mapping_dir / "reference_rna.h5ad"),
                "capacity_file": str(capacity_path),
                "paired_reference_rna": str(paired_dir / "reference_rna_holdout.h5ad"),
                "evaluator_spatial_rna": str(evaluator_dir / "spatial_rna_holdout.h5ad")}}
        write_json(output / "manifest.json", manifest)
        write_json(output / "preflight.json", inspection)
        write_json(output / "run_config.json", dict(config, code_version=manifest["code_version"]))
        write_json(output / "result.json", {key: manifest[key] for key in (
            "status", "operation", "code_version", "spatial_spots", "reference_cells",
            "mapping_features", "heldout_features_count", "total_capacity", "capacity_source",
            "mapping_truth_separated", "identity_truth")})
        return manifest
    except Exception as exc:
        if output.exists():
            write_json(output / "failure.json", {"status": "failed", "operation": "spot_rna_holdout_prepare",
                "error_type": type(exc).__name__, "message": str(exc)})
        raise
    finally:
        spatial.file.close()
        reference.file.close()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("config", type=Path)
    args = parser.parse_args()
    result = prepare_spot_rna_holdout(load_spot_rna_holdout_config(args.config))
    print(json.dumps({key: result[key] for key in ("status", "operation", "dataset_id",
        "split_id", "spatial_spots", "reference_cells", "mapping_features",
        "heldout_features_count", "total_capacity", "capacity_source", "identity_truth")}, indent=2))


if __name__ == "__main__":
    main()
