import json

import anndata as ad
import numpy as np
import pandas as pd
from scipy import sparse

from spatialmapkit.operations import operation_api
from spatialmapkit.spatial_protein_pattern_evaluation import (
    evaluate_spatial_protein_pattern,
    inspect_pattern_evaluation,
    load_pattern_evaluation_config,
)


def test_frozen_grid_evaluator_aligns_ids_and_reports_each_target(tmp_path):
    query_ids = ["q1", "q2", "q3", "q4"]
    coordinates = np.asarray([[0, 0], [1, 8], [2, 2], [9, 1]], dtype=float)
    rng = np.random.default_rng(2026)
    values = rng.integers(1, 100, size=(4, 37), dtype=np.int32)
    features = [f"p{i}" for i in range(37)]
    observed_order = [3, 1, 0, 2]
    observed = ad.AnnData(X=sparse.csr_matrix(values[observed_order]),
        obs=pd.DataFrame(index=[query_ids[i] for i in observed_order]),
        var=pd.DataFrame(index=features))
    observed.obsm["spatial"] = coordinates[observed_order]
    observed_path = tmp_path / "observed.h5ad"
    observed.write_h5ad(observed_path)
    predicted_obs = pd.DataFrame({"spatial_id": query_ids,
        "reference_id": [f"r{i}" for i in range(4)]},
        index=[f"assignment:{i}" for i in range(4)])
    predicted = ad.AnnData(X=sparse.csr_matrix(values), obs=predicted_obs,
        var=pd.DataFrame(index=features))
    predicted.uns["spatialmapkit_transfer"] = {"modality": "protein",
        "value_semantics": "selected_original_measurements", "generated_values": False,
        "task": "cell_unique"}
    predicted.uns["spatialmapkit_assignment"] = {"native_objective_preserved": np.bool_(True)}
    predicted_path = tmp_path / "predicted.h5ad"
    predicted.write_h5ad(predicted_path)
    counts = np.zeros((10, 10), dtype=int)
    for x, y in coordinates:
        counts[int(x), int(y)] += 1
    manifest_path = tmp_path / "query.json"
    manifest_path.write_text(json.dumps({"schema_version": 1,
        "status": "frozen_coordinate_only_split", "task": "cell_unique",
        "query_sample_size": 4, "query_ids": query_ids,
        "spatial_coverage": {"x_edges": list(range(11)), "y_edges": list(range(11)),
            "minimum_selected_cells_per_evaluable_bin": 1,
            "supported_bins": 4, "selected_cell_counts_by_bin": counts.tolist()}}))
    config_path = tmp_path / "evaluation.json"
    output = tmp_path / "evaluation"
    config_path.write_text(json.dumps({"schema_version": 1,
        "predicted": str(predicted_path), "observed": str(observed_path),
        "query_manifest": str(manifest_path), "output": str(output),
        "budget": {"memory_gib": 2, "disk_gib": 0.1, "threads": 1,
                   "timeout_seconds": 60, "max_output_gib": 0.1}}))
    config = load_pattern_evaluation_config(config_path)
    loader, inspector, worker = operation_api("spatial_protein_pattern_evaluation")
    assert loader(config_path)["schema_version"] == 1
    assert worker == "spatialmapkit.spatial_protein_pattern_evaluation_worker"
    assert inspector(config)["evaluator_truth_read"] is False
    assert inspect_pattern_evaluation(config)["grid_bins"] == 100
    result = evaluate_spatial_protein_pattern(config)
    assert result["evaluator_truth_read"] is True
    assert result["defined_feature_count"] == 37
    assert result["undefined_feature_count"] == 0
    assert result["median_spearman"] == 1.0
    assert result["transform"].startswith("per-cell CLR of log1p counts")
    assert result["assignment_provenance"]["native_objective_preserved"] is True
    assert json.loads((output / "result.json").read_text())["status"] == "completed"
    assert json.loads((output / "evaluation.json").read_text())["defined_feature_count"] == 37
