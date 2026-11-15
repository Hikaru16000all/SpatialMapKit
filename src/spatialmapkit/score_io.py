"""Interchange contract for developer-produced native score graphs."""
import json
from pathlib import Path

import numpy as np

from .errors import ContractError
from .matching import checked_ids
from .workflow import write_json


def write_score_graph(directory, *, row_indices, column_indices, scores, spatial_ids, reference_ids,
                      method_id, source_version, score_semantics, adaptation, environment=None,
                      method_parameters=None, model_assets=None, feature_ids=None):
    """Export a sparse native candidate graph; every listed edge is supported."""
    root = Path(directory)
    if root.exists():
        raise ContractError("score graph directory already exists")
    if not all(isinstance(v, str) and v for v in (method_id, source_version, adaptation)):
        raise ContractError("method/version/adaptation disclosures are required")
    if score_semantics not in {"similarity", "probability", "transport", "negative_distance"}:
        raise ContractError("unknown score semantics")
    provenance = {
        "environment": {} if environment is None else environment,
        "method_parameters": {} if method_parameters is None else method_parameters,
        "model_assets": {} if model_assets is None else model_assets,
    }
    for name, value in provenance.items():
        if not isinstance(value, dict) or any(not isinstance(key, str) or not key for key in value):
            raise ContractError(f"{name} must be a JSON object with nonempty string keys")
        try:
            json.dumps(value, allow_nan=False)
        except (TypeError, ValueError) as exc:
            raise ContractError(f"{name} must contain finite JSON values") from exc
    spatial = checked_ids(spatial_ids, "spatial cells")
    refs = checked_ids(reference_ids, "reference pool")
    features = None if feature_ids is None else checked_ids(feature_ids, "method feature IDs")
    root.mkdir(parents=True)
    np.savez_compressed(root / "edges.npz", row_indices=np.asarray(row_indices),
                        column_indices=np.asarray(column_indices), scores=np.asarray(scores))
    manifest = {"schema_version": 1, "method_id": method_id,
        "source_version": source_version, "score_semantics": score_semantics,
        "orientation": "spatial_by_reference", "spatial_ids": list(spatial), "reference_ids": list(refs),
        "adaptation": adaptation, "truth_input_used": False, "candidate_policy": "explicit_native_support",
        **provenance}
    if features is not None:
        manifest["feature_ids"] = list(features)
    write_json(root / "manifest.json", manifest)


def read_score_graph(directory, expected_spatial_ids, expected_reference_ids, *, expected_feature_ids=None):
    root = Path(directory)
    manifest = json.loads((root / "manifest.json").read_text(encoding="utf-8"))
    if (manifest.get("schema_version") != 1 or manifest.get("orientation") != "spatial_by_reference"
            or manifest.get("truth_input_used") is not False
            or manifest.get("candidate_policy") != "explicit_native_support"):
        raise ContractError("score graph contract or truth separation declaration invalid")
    if manifest.get("score_semantics") not in {"similarity", "probability", "transport", "negative_distance"}:
        raise ContractError("invalid score semantics")
    for name in ("method_id", "source_version", "adaptation"):
        if not isinstance(manifest.get(name), str) or not manifest[name]:
            raise ContractError("score graph lacks source/adaptation identity")
    for name in ("environment", "method_parameters", "model_assets"):
        value = manifest.get(name, {})
        if not isinstance(value, dict) or any(not isinstance(key, str) or not key for key in value):
            raise ContractError(f"score graph {name} must be a JSON object with nonempty string keys")
        try:
            json.dumps(value, allow_nan=False)
        except (TypeError, ValueError) as exc:
            raise ContractError(f"score graph {name} must contain finite JSON values") from exc
        manifest.setdefault(name, value)
    if manifest.get("spatial_ids") != list(expected_spatial_ids) or manifest.get("reference_ids") != list(expected_reference_ids):
        raise ContractError("native graph axes must exactly equal complete input axes; no reindexing or pool reduction")
    feature_ids = manifest.get("feature_ids")
    if feature_ids is not None:
        feature_ids = list(checked_ids(feature_ids, "native graph feature IDs"))
        manifest["feature_ids"] = feature_ids
    if expected_feature_ids is not None:
        expected_features = list(checked_ids(expected_feature_ids, "expected method feature IDs"))
        if feature_ids != list(expected_features):
            raise ContractError("native graph feature IDs must exactly equal the frozen method feature axis")
    with np.load(root / "edges.npz", allow_pickle=False) as archive:
        if set(archive.files) != {"row_indices", "column_indices", "scores"}:
            raise ContractError("unexpected sparse edge fields")
        rows, columns, values = (archive[name].copy() for name in ("row_indices", "column_indices", "scores"))
    if manifest["score_semantics"] in {"probability", "transport"} and (values <= 0).any():
        raise ContractError("native zero probability/transport must be absent, not positive support")
    return rows, columns, values, manifest
