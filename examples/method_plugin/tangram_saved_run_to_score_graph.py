"""Re-export a completed Tangram run's native probabilities as a score graph.

This is an interoperability bridge, not a Tangram trainer. It retains every
positive native probability edge and discloses that unique decoding is applied
separately by SpatialMapKit.

Usage:
  python tangram_saved_run_to_score_graph.py RUN_DIRECTORY SCORE_GRAPH_DIRECTORY MAPPING_CONFIG MAPPING_OUTPUT
"""
import json
from pathlib import Path
import sys

import numpy as np

from spatialmapkit.score_io import write_score_graph


def export_saved_run(run_directory, score_graph_directory, mapping_config, mapping_output):
    run = Path(run_directory).resolve()
    graph = Path(score_graph_directory).resolve()
    config_path = Path(mapping_config).resolve()
    output_path = Path(mapping_output).resolve()
    if not run.is_dir():
        raise SystemExit(f"Tangram run directory does not exist: {run}")
    if graph.exists() or config_path.exists() or output_path.exists():
        raise SystemExit("score graph, mapping config, and mapping output destinations must be new")

    config = json.loads((run / "run_config.json").read_text(encoding="utf-8"))
    mapping = json.loads((run / "mapping.json").read_text(encoding="utf-8"))
    result = json.loads((run / "result.json").read_text(encoding="utf-8"))
    provenance = mapping.get("provenance")
    if (config.get("method") != "tangram" or config.get("task") != "cell_unique"
            or result.get("status") != "completed"):
        raise SystemExit("only completed cell_unique Tangram runs can be re-exported")
    if not isinstance(provenance, dict) or provenance.get("native_version") != "1.0.4":
        raise SystemExit("mapping provenance must identify native tangram-sc 1.0.4")
    features = provenance.get("training_features")
    if not isinstance(features, list) or not features or any(not isinstance(x, str) or not x for x in features):
        raise SystemExit("mapping provenance lacks the exact native training feature list")

    with np.load(run / "native_scores.npz", allow_pickle=False) as archive:
        required = {"scores", "support", "spatial_ids", "reference_ids"}
        if not required.issubset(archive.files):
            raise SystemExit("saved Tangram scores lack native probabilities, support, or ID axes")
        scores = archive["scores"]
        decoder_support = archive["support"]
        spatial_ids = archive["spatial_ids"].astype(str).tolist()
        reference_ids = archive["reference_ids"].astype(str).tolist()
        if (scores.ndim != 2 or decoder_support.shape != scores.shape
                or scores.shape != (len(spatial_ids), len(reference_ids))):
            raise SystemExit("saved Tangram score matrix and complete ID axes disagree")
        if len(set(spatial_ids)) != len(spatial_ids) or len(set(reference_ids)) != len(reference_ids):
            raise SystemExit("saved Tangram spatial and reference axes must contain unique IDs")
        assignments = mapping.get("assignments")
        if not isinstance(assignments, list) or len(assignments) != len(spatial_ids):
            raise SystemExit("completed mapping assignments do not cover the saved spatial axis")
        assigned_spatial = [row.get("spatial_id") for row in assignments]
        assigned_reference = [row.get("reference_id") for row in assignments]
        if (len(set(assigned_spatial)) != len(assigned_spatial)
                or set(assigned_spatial) != set(spatial_ids)
                or not set(assigned_reference).issubset(reference_ids)):
            raise SystemExit("saved score axes do not match the completed assignment IDs")
        if not np.isfinite(scores).all() or (scores < 0).any():
            raise SystemExit("saved Tangram scores must be finite nonnegative native probabilities")
        # Older successful adapter runs stored decoder support only. Native
        # Tangram support is exactly its positive probability domain.
        support = archive["native_support"] if "native_support" in archive.files else scores > 0
        if not np.array_equal(support, scores > 0):
            raise SystemExit("saved native support does not exactly match positive native probabilities")
        if (decoder_support & ~support).any():
            raise SystemExit("saved decoder support includes a non-native probability edge")
        rows, columns = np.nonzero(support)
        edge_scores = scores[rows, columns]
        if len(rows) == 0:
            raise SystemExit("Tangram output contains no positive supported edges")

    code_version = config.get("code_version", {})
    method_params = dict(config.get("method_parameters", {}))
    source_decoder_policy = method_params.pop("flat_tie_policy", None)
    write_score_graph(graph, row_indices=rows, column_indices=columns, scores=edge_scores,
        spatial_ids=spatial_ids, reference_ids=reference_ids,
        method_id="external_tangram", source_version="tangram-sc==1.0.4",
        score_semantics="probability",
        adaptation=("Re-export saved Tangram native reference-by-spatial probabilities as spatial-by-reference edges; "
                    "derive older runs' native support as every positive probability edge; "
                    "retain every positive native probability, including positive ties; apply the project unique decoder separately"),
        environment={"source_run_package_version": code_version.get("package_version"),
                     "source_run_git_commit": code_version.get("git_commit"),
                     "native_method_version": "tangram-sc==1.0.4",
                     "torch_version": provenance.get("torch_version"),
                     "source_run_decoder_policy": source_decoder_policy},
        method_parameters=method_params, model_assets={}, feature_ids=features)

    new_config = {key: value for key, value in config.items()
                  if key not in {"method_parameters", "paired_modalities"}}
    new_config.update(method="native_score_graph", score_graph=str(graph), output=str(output_path))
    new_config.pop("code_version", None)
    config_path.parent.mkdir(parents=True, exist_ok=True)
    config_path.write_text(json.dumps(new_config, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    return {"score_graph": str(graph), "mapping_config": str(config_path),
            "supported_edges": int(len(rows)), "spatial_cells": len(spatial_ids),
            "reference_cells": len(reference_ids), "training_features": len(features)}


if __name__ == "__main__":
    if len(sys.argv) != 5:
        raise SystemExit("usage: tangram_saved_run_to_score_graph.py RUN_DIRECTORY SCORE_GRAPH_DIRECTORY MAPPING_CONFIG MAPPING_OUTPUT")
    print(json.dumps(export_saved_run(*sys.argv[1:]), indent=2))
