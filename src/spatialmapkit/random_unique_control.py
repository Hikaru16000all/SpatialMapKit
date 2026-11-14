"""Produce an evaluator-only null prediction by uniformly sampling a one-to-one injection."""
import json
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd

from .data import transfer_paired
from .errors import ContractError
from .matching import MappingResult, checked_ids
from .resources import Budget, preflight
from .workflow import code_identity, write_json


def load_random_control_config(path):
    path = Path(path).resolve()
    try:
        config = json.loads(path.read_text(encoding="utf-8"))
    except Exception as exc:
        raise ContractError(f"invalid random unique control config: {exc}") from exc
    required = {"schema_version", "query_manifest", "reference_protein", "seed", "output", "budget"}
    if not isinstance(config, dict) or set(config) != required or config.get("schema_version") != 1:
        raise ContractError("random unique control config requires schema 1, frozen query manifest, paired reference protein, seed, output and budget")
    for key in ("query_manifest", "reference_protein", "output"):
        if not isinstance(config[key], str) or not config[key].strip():
            raise ContractError(f"{key} must be a nonempty path")
        config[key] = str((path.parent / config[key]).resolve())
    if not isinstance(config["seed"], int) or isinstance(config["seed"], bool) or config["seed"] < 0:
        raise ContractError("seed must be a nonnegative integer")
    if not isinstance(config["budget"], dict):
        raise ContractError("budget must be an object")
    Budget(**config["budget"])
    return config


def _query_ids(path):
    try:
        manifest = json.loads(Path(path).read_text(encoding="utf-8"))
    except Exception as exc:
        raise ContractError(f"invalid frozen query manifest: {exc}") from exc
    if not isinstance(manifest, dict):
        raise ContractError("query manifest must be a JSON object")
    ids = manifest.get("query_ids")
    if (type(manifest.get("schema_version")) is not int or manifest.get("schema_version") != 1
            or manifest.get("status") != "frozen_coordinate_only_split"
            or manifest.get("task") != "cell_unique" or not isinstance(ids, list) or not ids
            or manifest.get("query_sample_size") != len(ids)):
        raise ContractError("random control requires a frozen coordinate-only cell_unique query manifest")
    return checked_ids(ids, "frozen query IDs")


def inspect_random_control(config):
    from .data import matrix_storage

    manifest = Path(config["query_manifest"])
    reference_path = Path(config["reference_protein"])
    output = Path(config["output"])
    if not manifest.is_file() or not reference_path.is_file() or output.exists() or not output.parent.is_dir():
        raise ContractError("frozen query manifest and reference protein H5AD must exist; output must be new under an existing parent")
    query_ids = _query_ids(manifest)
    estimate = matrix_storage(str(reference_path))["working_bytes"] + len(query_ids) * 256 + 256 * 1024**2
    resources = preflight(estimate, Budget(**config["budget"]), output.parent)
    reference = ad.read_h5ad(reference_path, backed="r")
    try:
        reference_ids = checked_ids(reference.obs_names.tolist(), "paired protein reference IDs")
        checked_ids(reference.var_names.tolist(), "paired protein feature IDs")
        if len(reference_ids) < len(query_ids):
            raise ContractError("reference pool is smaller than the frozen query; random unique assignment is infeasible")
        if set(query_ids).intersection(reference_ids):
            raise ContractError("query and reference IDs overlap; random control requires disjoint units")
        return {"operation": "random_unique_control", "status": "passed",
            "query_cells": len(query_ids), "reference_cells": len(reference_ids),
            "protein_features": reference.n_vars, "task": "cell_unique",
            "uniform_injection_feasible": True, "truth_read": False,
            "estimated_working_bytes": estimate, **resources}
    finally:
        reference.file.close()


def prepare_random_control(config):
    inspection = inspect_random_control(config)
    query_ids = _query_ids(config["query_manifest"])
    reference = ad.read_h5ad(config["reference_protein"], backed="r")
    try:
        reference_ids = checked_ids(reference.obs_names.tolist(), "paired protein reference IDs")
        selected = np.random.default_rng(config["seed"]).choice(
            np.asarray(reference_ids, dtype=object), size=len(query_ids), replace=False)
        result = MappingResult(tuple(query_ids), tuple(selected.tolist()),
            tuple(0.0 for _ in query_ids), "cell_unique",
            {"method_id": "uniform_random_unique_control", "seed": config["seed"],
             "assignment_law": "uniform injection from reference pool, sampled without replacement",
             "truth_read": False, "native_method_score": None})
        reference_lookup = {value: index for index, value in enumerate(reference_ids)}
        selected_reference = reference[[reference_lookup[name] for name in result.reference_ids], :].to_memory()
        predicted = transfer_paired(result, selected_reference, modality_name="protein",
                                    paired_reference_ids=result.reference_ids)
        predicted.uns["spatialmapkit_assignment"] = dict(result.provenance)
    finally:
        reference.file.close()
    output = Path(config["output"])
    output.mkdir()
    prediction_path = output / "random_protein_prediction.h5ad"
    predicted.write_h5ad(prediction_path)
    assignments_path = output / "assignments.tsv"
    pd.DataFrame({"spatial_id": query_ids, "reference_id": selected.astype(str)}).to_csv(
        assignments_path, sep="\t", index=False)
    checked = ad.read_h5ad(prediction_path, backed="r")
    try:
        checked_spatial = checked.obs["spatial_id"].astype(str).tolist()
        checked_reference = checked.obs["reference_id"].astype(str).tolist()
        if checked_spatial != list(query_ids):
            raise ContractError("saved random control spatial IDs changed during H5AD roundtrip")
        if checked_reference != selected.astype(str).tolist():
            raise ContractError("saved random control reference IDs changed during H5AD roundtrip")
        if len(set(checked_reference)) != len(query_ids):
            raise ContractError("saved random control contains repeated reference IDs")
        if checked.uns.get("spatialmapkit_transfer", {}).get("value_semantics") != "selected_original_measurements":
            raise ContractError("random control prediction lost original measured-value provenance")
    finally:
        checked.file.close()
    result_doc = {"status": "completed", "operation": "random_unique_control",
        "task": "cell_unique", "query_cells": len(query_ids),
        "reference_pool": inspection["reference_cells"], "unique_references": len(selected),
        "seed": config["seed"], "assignment_law": "uniform injection without replacement",
        "prediction": str(prediction_path), "assignments": str(assignments_path),
        "truth_read": False, "code_version": code_identity(),
        "claim": "random one-to-one transfer null only; not a mapping method or biological truth"}
    write_json(output / "result.json", result_doc)
    write_json(output / "preflight.json", inspection)
    write_json(output / "run_config.json", dict(config, code_version=result_doc["code_version"]))
    return result_doc
