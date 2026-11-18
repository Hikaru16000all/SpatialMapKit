"""Transfer one paired measured assay after a mapping assignment is frozen."""
import json
from pathlib import Path

import anndata as ad
import numpy as np
from scipy import sparse

from .data import transfer_paired
from .errors import ContractError
from .matching import MappingResult, checked_ids
from .resources import Budget, preflight
from .workflow import code_identity, write_json


def load_assignment_transfer_config(path):
    path = Path(path).resolve()
    try:
        config = json.loads(path.read_text(encoding="utf-8"))
    except Exception as exc:
        raise ContractError(f"invalid paired assignment transfer config: {exc}") from exc
    required = {"schema_version", "mapping", "query_manifest", "paired_modality", "modality", "output", "budget"}
    if not isinstance(config, dict) or set(config) != required or config.get("schema_version") != 1:
        raise ContractError("paired assignment transfer requires schema 1, mapping, frozen query manifest, paired assay, modality name, output and budget")
    for key in ("mapping", "query_manifest", "paired_modality", "output"):
        if not isinstance(config[key], str) or not config[key].strip():
            raise ContractError(f"{key} must be a nonempty path")
        config[key] = str((path.parent / config[key]).resolve())
    if config["modality"] not in {"rna", "atac", "protein"}:
        raise ContractError("modality must be rna, atac or protein")
    if not isinstance(config["budget"], dict):
        raise ContractError("budget must be an object")
    Budget(**config["budget"])
    return config


def _read_mapping(path):
    try:
        data = json.loads(Path(path).read_text(encoding="utf-8"))
    except Exception as exc:
        raise ContractError(f"invalid frozen mapping result: {exc}") from exc
    assignments = data.get("assignments") if isinstance(data, dict) else None
    if (not isinstance(data, dict) or data.get("task") != "cell_unique"
            or not isinstance(assignments, list) or not assignments):
        raise ContractError("paired transfer currently requires a completed cell_unique mapping.json")
    try:
        spatial_ids = checked_ids([item["spatial_id"] for item in assignments], "mapping spatial IDs")
        reference_ids = checked_ids([item["reference_id"] for item in assignments], "mapping reference IDs")
        scores = tuple(float(item["score"]) for item in assignments)
    except (KeyError, TypeError, ValueError) as exc:
        raise ContractError(f"mapping assignments lack valid spatial/reference IDs and scores: {exc}") from exc
    return data, MappingResult(spatial_ids, reference_ids, scores, "cell_unique",
        dict(data.get("provenance", {})))


def _query_manifest(path):
    try:
        data = json.loads(Path(path).read_text(encoding="utf-8"))
    except Exception as exc:
        raise ContractError(f"invalid frozen query manifest: {exc}") from exc
    if not isinstance(data, dict) or data.get("schema_version") != 1 or data.get("task") != "cell_unique":
        raise ContractError("paired transfer requires a frozen cell_unique query manifest")
    if data.get("status") == "frozen_coordinate_only_split":
        ids = data.get("query_ids")
        if not isinstance(ids, list) or data.get("query_sample_size") != len(ids):
            raise ContractError("coordinate-only query manifest has an invalid frozen query axis")
    elif (data.get("status") == "completed" and data.get("operation") == "slidetags_split_prepare"
            and data.get("identity_truth") is False and data.get("input_truth_separate_files") is True):
        ids = data.get("query_cell_ids")
        if not isinstance(ids, list):
            raise ContractError("frozen Slide-tags query manifest has no query cell axis")
    else:
        raise ContractError("paired transfer requires a frozen coordinate-only or Slide-tags cell_unique manifest")
    return checked_ids(ids, "frozen query IDs")


def _feature_holdout_provenance(path):
    """Return the frozen Slide-tags feature split carried by its source manifest."""
    data = json.loads(Path(path).read_text(encoding="utf-8"))
    if data.get("operation") != "slidetags_split_prepare":
        return None
    config = data.get("config", {})
    training = checked_ids(data.get("matching_rna_features", []), "mapping feature IDs")
    heldout = checked_ids(data.get("heldout_rna_features", []), "held-out feature IDs")
    if (not training or not heldout or set(training).intersection(heldout)
            or not isinstance(config.get("feature_seed"), int)
            or not isinstance(config.get("holdout_fraction"), (int, float))):
        raise ContractError("Slide-tags manifest has incomplete frozen RNA feature split provenance")
    return {
        "operation": "spatial_feature_holdout_prepare",
        "schema_version": 1,
        "dataset_id": data.get("dataset_id"),
        "role": "mapping_input_spatial_training_features",
        "source_path": config.get("source"),
        "mapping_input_forbidden": False,
        "feature_seed": config["feature_seed"],
        "holdout_fraction": config["holdout_fraction"],
        "training_feature_ids": list(training),
        "heldout_feature_ids": list(heldout),
    }


def inspect_assignment_transfer(config):
    from .data import matrix_storage

    mapping_path, manifest_path = Path(config["mapping"]), Path(config["query_manifest"])
    modality_path, output = Path(config["paired_modality"]), Path(config["output"])
    if (not mapping_path.is_file() or not manifest_path.is_file() or not modality_path.is_file()
            or output.exists() or not output.parent.is_dir()):
        raise ContractError("mapping result, frozen query manifest and paired assay must exist; output must be new under an existing parent")
    _, mapping = _read_mapping(mapping_path)
    query_ids = _query_manifest(manifest_path)
    if mapping.spatial_ids != query_ids:
        raise ContractError("completed mapping spatial axis/order differs from the frozen query manifest")
    estimate = (matrix_storage(str(modality_path))["working_bytes"] +
                len(mapping.spatial_ids) * 256 + 256 * 1024**2)
    resources = preflight(estimate, Budget(**config["budget"]), output.parent)
    modality = ad.read_h5ad(modality_path, backed="r")
    try:
        reference_ids = checked_ids(modality.obs_names.tolist(), "paired modality reference IDs")
        checked_ids(modality.var_names.tolist(), "paired modality feature IDs")
        if len(set(mapping.reference_ids).intersection(reference_ids)) != len(mapping.reference_ids):
            raise ContractError("paired modality does not contain every selected reference ID")
        if len(set(mapping.spatial_ids).intersection(reference_ids)):
            raise ContractError("spatial query IDs overlap paired reference IDs")
        return {"operation": "paired_assignment_transfer", "status": "passed",
            "task": "cell_unique", "modality": config["modality"],
            "assignments": len(mapping.spatial_ids), "reference_cells": len(reference_ids),
            "features": modality.n_vars, "all_selected_references_present": True,
            "evaluator_truth_read": False, "estimated_working_bytes": estimate, **resources}
    finally:
        modality.file.close()


def _exact(left, right):
    if sparse.issparse(left) or sparse.issparse(right):
        difference = sparse.csr_matrix(left) - sparse.csr_matrix(right)
        return difference.nnz == 0 or not np.any(difference.data != 0)
    return np.array_equal(np.asarray(left), np.asarray(right))


def transfer_completed_assignment(config):
    inspection = inspect_assignment_transfer(config)
    _, mapping = _read_mapping(config["mapping"])
    modality = ad.read_h5ad(config["paired_modality"], backed="r")
    try:
        reference_ids = checked_ids(modality.obs_names.tolist(), "paired modality reference IDs")
        reference_lookup = {value: index for index, value in enumerate(reference_ids)}
        positions = [reference_lookup[value] for value in mapping.reference_ids]
        selected = modality[positions, :].to_memory()
        transferred = transfer_paired(mapping, selected, modality_name=config["modality"],
            paired_reference_ids=mapping.reference_ids)
    finally:
        modality.file.close()
    transferred.uns["spatialmapkit_transfer"]["assignment_source"] = str(Path(config["mapping"]).resolve())
    transferred.uns["spatialmapkit_transfer"]["assignment_method"] = mapping.provenance.get("method")
    transferred.uns["spatialmapkit_transfer"]["assignment_method_id"] = mapping.provenance.get("method_id")
    transferred.uns["spatialmapkit_transfer"]["transfer_code_version"] = code_identity()
    transferred.uns["spatialmapkit_assignment"] = dict(mapping.provenance,
        assignment_source=str(Path(config["mapping"]).resolve()))
    feature_holdout = _feature_holdout_provenance(config["query_manifest"])
    if feature_holdout is not None:
        transferred.uns["spatialmapkit_transfer"]["feature_holdout"] = feature_holdout
    output = Path(config["output"])
    output.mkdir()
    prediction_path = output / f"transferred_{config['modality']}.h5ad"
    transferred.write_h5ad(prediction_path)
    checked = ad.read_h5ad(prediction_path, backed="r")
    source = ad.read_h5ad(config["paired_modality"], backed="r")
    try:
        actual_ids = checked.obs["spatial_id"].astype(str).tolist()
        actual_refs = checked.obs["reference_id"].astype(str).tolist()
        if actual_ids != list(mapping.spatial_ids) or actual_refs != list(mapping.reference_ids):
            raise ContractError("transferred prediction assignment axes changed during H5AD roundtrip")
        if checked.var_names.astype(str).tolist() != source.var_names.astype(str).tolist():
            raise ContractError("transferred feature axis changed during H5AD roundtrip")
        source_lookup = {str(value): index for index, value in enumerate(source.obs_names)}
        source_rows = [source_lookup[value] for value in mapping.reference_ids]
        original = source[source_rows, :].to_memory().X
        saved = checked.X.to_memory() if hasattr(checked.X, "to_memory") else checked.X
        if not _exact(saved, original):
            raise ContractError("transferred modality values differ from selected original reference rows")
    finally:
        checked.file.close()
        source.file.close()
    result = {"status": "completed", "operation": "paired_assignment_transfer",
        "task": "cell_unique", "modality": config["modality"],
        "assignments": len(mapping.spatial_ids), "features": int(transferred.n_vars),
        "prediction": str(prediction_path), "all_values_and_axes_exact": True,
        "evaluator_truth_read": False, "code_version": code_identity(),
        "claim": "exact paired-measurement transfer after frozen assignment; no mapping re-run or evaluator truth read"}
    write_json(output / "result.json", result)
    write_json(output / "preflight.json", inspection)
    write_json(output / "run_config.json", dict(config, operation="paired_assignment_transfer",
        code_version=result["code_version"]))
    return result
