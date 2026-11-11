"""Interchange contract for developer-produced native score graphs."""
import json
from pathlib import Path

import numpy as np

from .errors import ContractError
from .matching import checked_ids
from .workflow import write_json


def write_score_graph(directory, *, row_indices, column_indices, scores, spatial_ids, reference_ids,
                      method_id, source_version, score_semantics, adaptation):
    """Export a sparse native candidate graph; every listed edge is supported."""
    root = Path(directory)
    if root.exists():
        raise ContractError("score graph directory already exists")
    if not all(isinstance(v, str) and v for v in (method_id, source_version, adaptation)):
        raise ContractError("method/version/adaptation disclosures are required")
    if score_semantics not in {"similarity", "probability", "transport", "negative_distance"}:
        raise ContractError("unknown score semantics")
    spatial = checked_ids(spatial_ids, "spatial cells")
    refs = checked_ids(reference_ids, "reference pool")
    root.mkdir(parents=True)
    np.savez_compressed(root / "edges.npz", row_indices=np.asarray(row_indices),
                        column_indices=np.asarray(column_indices), scores=np.asarray(scores))
    write_json(root / "manifest.json", {"schema_version": 1, "method_id": method_id,
        "source_version": source_version, "score_semantics": score_semantics,
        "orientation": "spatial_by_reference", "spatial_ids": list(spatial), "reference_ids": list(refs),
        "adaptation": adaptation, "truth_input_used": False, "candidate_policy": "explicit_native_support"})


def read_score_graph(directory, expected_spatial_ids, expected_reference_ids):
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
    if manifest.get("spatial_ids") != list(expected_spatial_ids) or manifest.get("reference_ids") != list(expected_reference_ids):
        raise ContractError("native graph axes must exactly equal complete input axes; no reindexing or pool reduction")
    with np.load(root / "edges.npz", allow_pickle=False) as archive:
        if set(archive.files) != {"row_indices", "column_indices", "scores"}:
            raise ContractError("unexpected sparse edge fields")
        rows, columns, values = (archive[name].copy() for name in ("row_indices", "column_indices", "scores"))
    if manifest["score_semantics"] in {"probability", "transport"} and (values <= 0).any():
        raise ContractError("native zero probability/transport must be absent, not positive support")
    return rows, columns, values, manifest
