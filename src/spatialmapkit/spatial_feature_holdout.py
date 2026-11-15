"""Prepare fixed training/evaluation feature axes from paired spatial and reference RNA."""
import json
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
from scipy import sparse

from .errors import ContractError
from .matching import checked_ids
from .resources import Budget, preflight
from .workflow import code_identity, write_json


def load_feature_holdout_config(path):
    path = Path(path).resolve()
    try:
        config = json.loads(path.read_text(encoding="utf-8"))
    except Exception as exc:
        raise ContractError(f"invalid feature holdout config: {exc}") from exc
    required = {"schema_version", "spatial_source", "reference_source", "dataset_id",
                "feature_seed", "holdout_fraction", "output", "budget"}
    if not isinstance(config, dict) or set(config) != required or config.get("schema_version") != 1:
        raise ContractError("feature holdout config requires schema 1, two H5AD sources, dataset, seed, fraction, output and budget")
    for key in ("spatial_source", "reference_source", "output"):
        if not isinstance(config[key], str) or not config[key].strip():
            raise ContractError(f"{key} must be a nonempty path")
        config[key] = str((path.parent / config[key]).resolve())
    if not isinstance(config["dataset_id"], str) or not config["dataset_id"].strip():
        raise ContractError("dataset_id must be a nonempty string")
    if type(config["feature_seed"]) is not int or config["feature_seed"] < 0:
        raise ContractError("feature_seed must be a nonnegative integer")
    fraction = config["holdout_fraction"]
    if not isinstance(fraction, (int, float)) or isinstance(fraction, bool) or not 0 < fraction < 1:
        raise ContractError("holdout_fraction must be between zero and one")
    if not isinstance(config["budget"], dict):
        raise ContractError("budget must be an object")
    Budget(**config["budget"])
    return config


def _shared_feature_split(spatial_features, reference_features, fraction, seed):
    spatial_features = checked_ids(spatial_features, "spatial feature IDs")
    reference_features = checked_ids(reference_features, "reference feature IDs")
    common = sorted(set(spatial_features).intersection(reference_features))
    if len(common) < 3:
        raise ContractError("at least three exact shared feature IDs are required")
    permutation = np.random.default_rng(seed).permutation(len(common))
    n_held = int(len(common) * fraction)
    if n_held < 1 or len(common) - n_held < 2:
        raise ContractError("feature split must leave at least one held-out and two training features")
    held = sorted(common[index] for index in permutation[:n_held])
    training = sorted(common[index] for index in permutation[n_held:])
    return training, held, common


def inspect_feature_holdout(config):
    spatial_path = Path(config["spatial_source"])
    reference_path = Path(config["reference_source"])
    output = Path(config["output"])
    if (not spatial_path.is_file() or not reference_path.is_file() or output.exists()
            or not output.parent.is_dir()):
        raise ContractError("both source H5ADs must exist and output must be new under an existing parent")
    from .data import matrix_storage
    estimate = (matrix_storage(str(spatial_path))["working_bytes"]
                + matrix_storage(str(reference_path))["working_bytes"]) * 2 + 512 * 1024**2
    resources = preflight(estimate, Budget(**config["budget"]), output.parent)
    spatial = ad.read_h5ad(spatial_path, backed="r")
    reference = ad.read_h5ad(reference_path, backed="r")
    try:
        spatial_ids = checked_ids(spatial.obs_names.astype(str).tolist(), "spatial observation IDs")
        reference_ids = checked_ids(reference.obs_names.astype(str).tolist(), "reference observation IDs")
        training, held, common = _shared_feature_split(
            spatial.var_names.astype(str).tolist(), reference.var_names.astype(str).tolist(),
            config["holdout_fraction"], config["feature_seed"])
        coordinates = None
        if "spatial" in spatial.obsm:
            coordinates = np.asarray(spatial.obsm["spatial"])
            if coordinates.ndim != 2 or coordinates.shape[0] != len(spatial_ids):
                raise ContractError("spatial coordinate rows do not match spatial observations")
            if not np.issubdtype(coordinates.dtype, np.number) or not np.isfinite(coordinates).all():
                raise ContractError("spatial coordinates must be finite numeric values")
        return {"operation": "spatial_feature_holdout_prepare", "status": "passed",
            "spatial_observations": len(spatial_ids), "reference_observations": len(reference_ids),
            "shared_features": len(common), "training_features": len(training),
            "heldout_features": len(held), "spatial_coordinates_available": coordinates is not None,
            "evaluator_values_materialized": True, "mapping_inputs_exclude_heldout_values": True,
            "estimated_working_bytes": estimate,
            "claim": "preflight only; no output data written", **resources}
    finally:
        spatial.file.close()
        reference.file.close()


def _matrix_exact(left, right):
    if hasattr(left, "to_memory"):
        left = left.to_memory()
    if hasattr(right, "to_memory"):
        right = right.to_memory()
    left, right = left.X if isinstance(left, ad.AnnData) else left, right.X if isinstance(right, ad.AnnData) else right
    if sparse.issparse(left) or sparse.issparse(right):
        difference = sparse.csr_matrix(left) - sparse.csr_matrix(right)
        return difference.nnz == 0 or not np.any(difference.data != 0)
    return np.array_equal(np.asarray(left), np.asarray(right))


def _materialize(source, feature_ids, output_path, *, dataset_id, role, training_feature_ids,
                 heldout_feature_ids, feature_seed, holdout_fraction):
    feature_lookup = {str(name): index for index, name in enumerate(source.var_names)}
    positions = [feature_lookup[name] for name in feature_ids]
    selected = source[:, positions].to_memory()
    obs = pd.DataFrame(index=pd.Index(source.obs_names.astype(str), name="observation_id"))
    var = source.var.iloc[positions].copy()
    var.index = pd.Index(feature_ids, name=source.var_names.name)
    result = ad.AnnData(X=selected.X.copy(), obs=obs, var=var)
    if role in {"mapping_input_spatial_training_features", "evaluator_only_spatial_features"} and "spatial" in source.obsm:
        result.obsm["spatial"] = np.asarray(source.obsm["spatial"]).copy()
    result.uns["spatialmapkit_feature_holdout"] = {
        "operation": "spatial_feature_holdout_prepare",
        "schema_version": 1, "dataset_id": dataset_id, "role": role,
        "source_path": str(Path(source.filename).resolve()),
        "mapping_input_forbidden": role == "evaluator_only_spatial_features",
        "feature_seed": feature_seed, "holdout_fraction": holdout_fraction,
        "training_feature_ids": training_feature_ids,
        "heldout_feature_ids": heldout_feature_ids}
    result.write_h5ad(output_path, compression="gzip")


def prepare_feature_holdout(config):
    inspection = inspect_feature_holdout(config)
    spatial_path, reference_path = Path(config["spatial_source"]), Path(config["reference_source"])
    output = Path(config["output"])
    spatial = ad.read_h5ad(spatial_path, backed="r")
    reference = ad.read_h5ad(reference_path, backed="r")
    try:
        training, held, common = _shared_feature_split(
            spatial.var_names.astype(str).tolist(), reference.var_names.astype(str).tolist(),
            config["holdout_fraction"], config["feature_seed"])
        output.mkdir()
        (output / "mapping_inputs").mkdir()
        (output / "evaluator_only").mkdir()
        spatial_train_path = output / "mapping_inputs/spatial_training.h5ad"
        reference_train_path = output / "mapping_inputs/reference_training.h5ad"
        evaluator_path = output / "evaluator_only/spatial_heldout_features.h5ad"
        _materialize(spatial, training, spatial_train_path, dataset_id=config["dataset_id"],
            role="mapping_input_spatial_training_features", training_feature_ids=training,
            heldout_feature_ids=held, feature_seed=config["feature_seed"],
            holdout_fraction=config["holdout_fraction"])
        _materialize(reference, training, reference_train_path, dataset_id=config["dataset_id"],
            role="mapping_input_reference_training_features", training_feature_ids=training,
            heldout_feature_ids=held, feature_seed=config["feature_seed"],
            holdout_fraction=config["holdout_fraction"])
        _materialize(spatial, held, evaluator_path, dataset_id=config["dataset_id"],
            role="evaluator_only_spatial_features", training_feature_ids=training,
            heldout_feature_ids=held, feature_seed=config["feature_seed"],
            holdout_fraction=config["holdout_fraction"])
        source_spatial_features = {str(name): index for index, name in enumerate(spatial.var_names)}
        source_reference_features = {str(name): index for index, name in enumerate(reference.var_names)}
        written_spatial = ad.read_h5ad(spatial_train_path, backed="r")
        written_reference = ad.read_h5ad(reference_train_path, backed="r")
        written_evaluator = ad.read_h5ad(evaluator_path, backed="r")
        try:
            if (written_spatial.obs_names.astype(str).tolist() != spatial.obs_names.astype(str).tolist()
                    or written_evaluator.obs_names.astype(str).tolist() != spatial.obs_names.astype(str).tolist()
                    or written_reference.obs_names.astype(str).tolist() != reference.obs_names.astype(str).tolist()):
                raise ContractError("saved observation axes differ from source order")
            if (written_spatial.var_names.astype(str).tolist() != training
                    or written_reference.var_names.astype(str).tolist() != training
                    or written_evaluator.var_names.astype(str).tolist() != held):
                raise ContractError("saved training and evaluator feature axes differ from the frozen split")
            spatial_train_source = spatial[:, [source_spatial_features[x] for x in training]]
            reference_train_source = reference[:, [source_reference_features[x] for x in training]]
            spatial_held_source = spatial[:, [source_spatial_features[x] for x in held]]
            if not (_matrix_exact(written_spatial, spatial_train_source)
                    and _matrix_exact(written_reference, reference_train_source)
                    and _matrix_exact(written_evaluator, spatial_held_source)):
                raise ContractError("saved assay values differ from selected source rows/features")
            if "spatial" in spatial.obsm:
                coords = np.asarray(spatial.obsm["spatial"])
                for written in (written_spatial, written_evaluator):
                    if "spatial" not in written.obsm or not np.array_equal(np.asarray(written.obsm["spatial"]), coords):
                        raise ContractError("saved spatial coordinates differ from source order/values")
        finally:
            written_spatial.file.close()
            written_reference.file.close()
            written_evaluator.file.close()
        manifest = {"operation": "spatial_feature_holdout_prepare", "code_version": code_identity(),
            "dataset_id": config["dataset_id"], "source_spatial": str(spatial_path),
            "source_reference": str(reference_path), "feature_seed": config["feature_seed"],
            "holdout_fraction": config["holdout_fraction"], "shared_feature_ids": common,
            "training_feature_ids": training, "heldout_feature_ids": held,
            "spatial_observation_ids": spatial.obs_names.astype(str).tolist(),
            "reference_observation_ids": reference.obs_names.astype(str).tolist(),
            "evaluator_values_materialized": True, "mapping_inputs_exclude_heldout_values": True,
            "value_and_axis_audit_passed": True,
            "claim": "fixed feature holdout for measured spatial RNA recovery; no cell identity or biological replication claim"}
    finally:
        spatial.file.close()
        reference.file.close()
    write_json(output / "manifest.json", manifest)
    write_json(output / "preflight.json", inspection)
    result = {"status": "completed", "operation": "spatial_feature_holdout_prepare",
        "dataset_id": config["dataset_id"], "spatial_observations": len(manifest["spatial_observation_ids"]),
        "reference_observations": len(manifest["reference_observation_ids"]),
        "training_features": len(manifest["training_feature_ids"]),
        "heldout_features": len(manifest["heldout_feature_ids"]),
        "value_and_axis_audit_passed": True, "evaluator_values_materialized": True,
        "mapping_inputs_exclude_heldout_values": True,
        "claim": manifest["claim"]}
    write_json(output / "result.json", result)
    return result
