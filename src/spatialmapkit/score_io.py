"""Interchange contract for developer-produced native score graphs."""
import json
from pathlib import Path
import zipfile

import numpy as np

from .errors import ContractError
from .matching import checked_ids
from .workflow import write_json


def score_graph_edge_row_counts(directory, n_spatial):
    """Count supported edges per spatial row while streaming only the row-index member."""
    path = Path(directory) / "edges.npz"
    counts = np.zeros(int(n_spatial), dtype=np.int64)
    try:
        with zipfile.ZipFile(path) as archive, archive.open("row_indices.npy") as stream:
            version = np.lib.format.read_magic(stream)
            if version == (1, 0):
                shape, fortran_order, dtype = np.lib.format.read_array_header_1_0(stream)
            elif version == (2, 0):
                shape, fortran_order, dtype = np.lib.format.read_array_header_2_0(stream)
            else:
                raise ContractError(f"unsupported native row-index array version: {version}")
            if (len(shape) != 1 or dtype.kind not in "iu" or fortran_order
                    or n_spatial < 1):
                raise ContractError("native score graph row-index header is invalid")
            remaining = int(shape[0])
            pending = b""
            chunk_bytes = 8 * 1024**2
            while remaining:
                block = stream.read(min(remaining * dtype.itemsize, chunk_bytes))
                if not block:
                    raise ContractError("native score graph row-index data ended early")
                pending += block
                usable = len(pending) - len(pending) % dtype.itemsize
                if not usable:
                    continue
                rows = np.frombuffer(pending[:usable], dtype=dtype)
                if (rows < 0).any() or (rows >= n_spatial).any():
                    raise ContractError("native score graph row index is outside the spatial axis")
                counts += np.bincount(rows.astype(np.int64, copy=False), minlength=n_spatial)
                remaining -= len(rows)
                pending = pending[usable:]
            if pending or stream.read(1):
                raise ContractError("native score graph row-index payload has unexpected trailing data")
    except (OSError, zipfile.BadZipFile, KeyError, ValueError) as exc:
        raise ContractError("cannot read native score graph row-index metadata") from exc
    return counts


def write_score_graph(directory, *, row_indices, column_indices, scores, spatial_ids, reference_ids,
                      method_id, source_version, score_semantics, adaptation, environment=None,
                      method_parameters=None, model_assets=None, feature_ids=None,
                      sampled_reference_instances=None):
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
    if sampled_reference_instances is not None:
        if method_id != "CytoSPACE" or not isinstance(sampled_reference_instances, list) or not sampled_reference_instances:
            raise ContractError("sampled reference instances require a nonempty CytoSPACE instance axis")
        instance_ids = []
        for index, item in enumerate(sampled_reference_instances):
            if (not isinstance(item, dict) or item.get("instance_index") != index
                    or not isinstance(item.get("instance_id"), str)
                    or not isinstance(item.get("reference_id"), str)
                    or item["reference_id"] not in refs):
                raise ContractError("sampled reference instance axis is malformed")
            instance_ids.append(item["instance_id"])
        checked_ids(instance_ids, "sampled reference instances")
        manifest["sampled_reference_instances"] = sampled_reference_instances
    write_json(root / "manifest.json", manifest)


def read_score_graph(directory, expected_spatial_ids, expected_reference_ids, *, expected_feature_ids=None,
                     allow_feature_subset=False):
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
    instances = manifest.get("sampled_reference_instances")
    if instances is not None:
        if not isinstance(instances, list) or not instances:
            raise ContractError("sampled reference instances must be a nonempty list")
        instance_ids = []
        for index, item in enumerate(instances):
            if (not isinstance(item, dict) or item.get("instance_index") != index
                    or not isinstance(item.get("instance_id"), str)
                    or not isinstance(item.get("reference_id"), str)
                    or item["reference_id"] not in expected_reference_ids):
                raise ContractError("sampled reference instance axis is malformed or references an unknown source ID")
            instance_ids.append(item["instance_id"])
        checked_ids(instance_ids, "sampled reference instances")
        if manifest.get("method_id") != "CytoSPACE":
            raise ContractError("with-replacement reference instances are restricted to CytoSPACE score graphs")
        manifest["reference_instance_ids"] = instance_ids
        manifest["reference_instance_source_ids"] = [item["reference_id"] for item in instances]
    feature_ids = manifest.get("feature_ids")
    if feature_ids is not None:
        feature_ids = list(checked_ids(feature_ids, "native graph feature IDs"))
        manifest["feature_ids"] = feature_ids
    if expected_feature_ids is not None:
        expected_features = list(checked_ids(expected_feature_ids, "expected method feature IDs"))
        if feature_ids != expected_features:
            subset_is_valid = (allow_feature_subset and feature_ids is not None
                and set(feature_ids).issubset(expected_features))
            if not subset_is_valid:
                raise ContractError("native graph feature IDs must match the frozen method feature axis")
    with np.load(root / "edges.npz", allow_pickle=False) as archive:
        if set(archive.files) != {"row_indices", "column_indices", "scores"}:
            raise ContractError("unexpected sparse edge fields")
        rows, columns, values = (archive[name].copy() for name in ("row_indices", "column_indices", "scores"))
    if manifest["score_semantics"] in {"probability", "transport"} and (values <= 0).any():
        raise ContractError("native zero probability/transport must be absent, not positive support")
    candidate_count = len(manifest.get("reference_instance_ids", expected_reference_ids))
    if (rows.ndim != 1 or columns.shape != rows.shape or values.shape != rows.shape
            or rows.dtype.kind not in "iu" or columns.dtype.kind not in "iu"
            or (rows < 0).any() or (rows >= len(expected_spatial_ids)).any()
            or (columns < 0).any() or (columns >= candidate_count).any()
            or not np.isfinite(values).all()):
        raise ContractError("native graph edges do not match their declared candidate axes")
    return rows, columns, values, manifest
