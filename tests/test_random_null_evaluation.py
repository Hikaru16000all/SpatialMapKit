import json

import anndata as ad
import numpy as np
import pandas as pd
from scipy import sparse

from spatialmapkit.data import transfer_paired
from spatialmapkit.matching import MappingResult
from spatialmapkit.operations import operation_api
from spatialmapkit.api import inspect_operation, run_operation
from spatialmapkit.mcp_server import tools as mcp_tools
from spatialmapkit.random_null_evaluation import (
    evaluate_random_null,
    inspect_random_null,
    load_random_null_config,
)
from spatialmapkit.workflow import write_json


def _budget():
    return {"memory_gib": 2, "disk_gib": 0.1, "threads": 1,
            "timeout_seconds": 60, "max_output_gib": 0.1}


def _write_cell_case(root, modality_name="protein"):
    query_ids = ["q1", "q2", "q3", "q4"]
    reference_ids = ["r1", "r2", "r3", "r4", "r5"]
    feature_ids = ["g1", "g2", "g3"]
    values = np.asarray([[1, 3, 0], [4, 0, 2], [0, 5, 3], [3, 2, 5], [2, 4, 1]], dtype=float)
    reference = ad.AnnData(X=sparse.csr_matrix(values),
        obs=pd.DataFrame(index=reference_ids), var=pd.DataFrame(index=feature_ids))
    reference_path = root / "reference.h5ad"
    reference.write_h5ad(reference_path)
    result = MappingResult(tuple(query_ids), tuple(reference_ids[:4]), (1., 1., 1., 1.),
        "cell_unique", {"method": "fixture", "method_id": "fixture"})
    prediction = transfer_paired(result, reference[:4, :], modality_name=modality_name,
                                 paired_reference_ids=reference_ids[:4])
    prediction_path = root / "prediction.h5ad"
    prediction.write_h5ad(prediction_path)
    observed_path = root / "observed.h5ad"
    ad.AnnData(X=sparse.csr_matrix(values[:4]),
        obs=pd.DataFrame(index=query_ids), var=pd.DataFrame(index=feature_ids)).write_h5ad(observed_path)
    mapping_path = root / "mapping.json"
    write_json(mapping_path, result.as_dict())
    manifest_path = root / "query.json"
    write_json(manifest_path, {"schema_version": 1, "status": "completed",
        "operation": "slidetags_split_prepare", "dataset_id": "cell-fixture",
        "config": {"dataset_id": "cell-fixture", "query_cells": len(query_ids)},
        "task": "cell_unique", "query_cell_ids": query_ids,
        "reference_cell_ids": reference_ids, "identity_truth": False,
        "input_truth_separate_files": True})
    return mapping_path, prediction_path, manifest_path, reference_path, observed_path


def _write_spot_case(root):
    spot_ids = ["p1", "p2"]
    capacities = [2, 1]
    reference_ids = ["r1", "r2", "r3", "r4"]
    feature_ids = ["g1", "g2", "g3"]
    values = np.asarray([[1, 3, 0], [4, 0, 2], [0, 5, 3], [3, 2, 5]], dtype=float)
    reference = ad.AnnData(X=sparse.csr_matrix(values),
        obs=pd.DataFrame(index=reference_ids), var=pd.DataFrame(index=feature_ids))
    reference.uns["spatialmapkit_feature_split"] = {
        "schema_version": 1, "split_id": "spot-fixture", "role": "paired_reference_rna_transfer_only",
        "matching_features": ["m1", "m2"], "heldout_features": feature_ids}
    reference_path = root / "reference.h5ad"
    reference.write_h5ad(reference_path)
    result = MappingResult(("p1", "p1", "p2"), tuple(reference_ids[:3]), (1., 1., 1.),
        "spot_capacity", {"method": "fixture", "method_id": "fixture", "capacity_source": "user",
            "capacities": {"p1": 2, "p2": 1}})
    prediction = transfer_paired(result, reference[:3, :], modality_name="rna",
                                 paired_reference_ids=reference_ids[:3])
    prediction_path = root / "prediction.h5ad"
    prediction.write_h5ad(prediction_path)
    observed = ad.AnnData(X=sparse.csr_matrix([values[0] + values[1], values[2]]),
        obs=pd.DataFrame(index=spot_ids), var=pd.DataFrame(index=feature_ids))
    observed.uns["spatialmapkit_feature_split"] = {
        "role": "evaluator_only_spatial_rna", "split_id": "spot-fixture",
        "matching_features": ["m1", "m2"], "heldout_features": feature_ids}
    observed_path = root / "observed.h5ad"
    observed.write_h5ad(observed_path)
    mapping_path = root / "mapping.json"
    write_json(mapping_path, result.as_dict())
    manifest_path = root / "query.json"
    write_json(manifest_path, {"schema_version": 1, "status": "completed",
        "operation": "spot_rna_holdout_prepare", "dataset_id": "fixture",
        "task": "spot_capacity", "spatial_ids": spot_ids, "capacities": capacities,
        "total_capacity": sum(capacities), "capacity_source": "registered_fixture",
        "mapping_truth_separated": True})
    return mapping_path, prediction_path, manifest_path, reference_path, observed_path


def _config(root, inputs, *, modality, evidence, seed=13, replicates=5,
            bootstrap_replicates=0, bootstrap_seed=None):
    mapping, prediction, manifest, reference, observed = inputs
    config = {"schema_version": 1, "mapping": str(mapping), "prediction": str(prediction),
        "query_manifest": str(manifest), "reference_modality": str(reference),
        "observed": str(observed), "modality": modality, "evidence": evidence,
        "seed": seed, "replicates": replicates, "block_features": 2,
        "memory_mib": 256, "output": str(root / "null-report"), "budget": _budget()}
    if bootstrap_replicates:
        config["bootstrap_replicates"] = bootstrap_replicates
        config["bootstrap_seed"] = seed + 1 if bootstrap_seed is None else bootstrap_seed
    config_path = root / "config.json"
    write_json(config_path, config)
    return config_path


def test_random_null_evaluation_is_registered_and_reproducible(tmp_path):
    inputs = _write_cell_case(tmp_path)
    config_path = _config(tmp_path, inputs, modality="protein",
        evidence="paired_measured_modality", seed=29)
    first = load_random_null_config(config_path)
    loader, inspector, worker = operation_api("random_null_evaluation")
    assert worker == "spatialmapkit.random_null_evaluation_worker"
    tool_schemas = {item["name"]: item["inputSchema"] for item in mcp_tools()}
    for tool_name in ("inspect_operation", "submit_operation"):
        assert "random_null_evaluation" in tool_schemas[tool_name]["properties"]["operation"]["enum"]
    assert loader(config_path)["replicates"] == 5
    assert inspector(first)["truth_values_read"] is False
    result = evaluate_random_null(first)
    assert result["status"] == "completed"
    assert result["assignment_generation_truth_read"] is False
    assert result["common_defined_features"] >= 1
    assert set(result["null_distributions"]) == {"uniform_injection", "conditional_permutation"}
    assert all(len(item["scores"]) == 5 for item in result["null_distributions"].values())
    saved = json.loads((tmp_path / "null-report" / "report.json").read_text())
    assert saved["method_score_common_features"] == result["method_score_common_features"]
    assert (tmp_path / "null-report" / "null_distribution.tsv").is_file()
    repeat_dir = tmp_path / "repeat"
    repeat_dir.mkdir()
    repeat_config = load_random_null_config(_config(repeat_dir, inputs, modality="protein",
        evidence="paired_measured_modality", seed=29))
    repeated = evaluate_random_null(repeat_config)
    for model in result["null_distributions"]:
        assert result["null_distributions"][model]["scores"] == repeated["null_distributions"][model]["scores"]


def test_rna_null_reports_query_bootstrap_interval_and_effect_sizes(tmp_path):
    inputs = _write_cell_case(tmp_path, modality_name="rna")
    config_path = _config(tmp_path, inputs, modality="rna",
        evidence="paired_measured_modality", seed=41, replicates=5,
        bootstrap_replicates=40, bootstrap_seed=501)
    config = load_random_null_config(config_path)

    inspection = inspect_random_null(config)
    result = evaluate_random_null(config)

    assert inspection["bootstrap_replicates"] == 40
    assert result["method_score_bootstrap"]["seed"] == 501
    assert result["method_score_bootstrap"]["valid_replicates"] == 40
    interval = result["method_score_bootstrap"]["percentile_95_interval"]
    assert len(interval) == 2 and interval[0] <= interval[1]
    assert all("method_minus_null_mean" in row
               for row in result["null_distributions"].values())


def test_random_null_evaluation_preserves_spot_capacities_and_aggregates(tmp_path):
    inputs = _write_spot_case(tmp_path)
    config = load_random_null_config(_config(tmp_path, inputs, modality="rna",
        evidence="heldout_features", seed=31, replicates=3))
    inspection = inspect_random_null(config)
    assert inspection["task"] == "spot_capacity"
    result = evaluate_random_null(config)
    assert result["task"] == "spot_capacity"
    assert np.isclose(result["method_score_common_features"], 1.0)
    assert len(result["null_distributions"]["uniform_injection"]["scores"]) == 3


def test_heldout_rna_null_accepts_full_paired_reference_axes(tmp_path):
    inputs = _write_cell_case(tmp_path)
    mapping_path, prediction_path, manifest_path, reference_path, observed_path = inputs
    prediction = ad.read_h5ad(prediction_path)
    prediction.uns["spatialmapkit_transfer"]["feature_holdout"] = {
        "operation": "spatial_feature_holdout_prepare", "schema_version": 1,
        "dataset_id": "cell-fixture", "role": "mapping_input_spatial_training_features",
        "feature_seed": 23, "holdout_fraction": 0.34,
        "training_feature_ids": ["g1", "g2"], "heldout_feature_ids": ["g3"],
        "mapping_input_forbidden": False}
    prediction.uns["spatialmapkit_assignment"]["shared_features"] = ["g1", "g2"]
    prediction.write_h5ad(prediction_path)
    observed = ad.read_h5ad(observed_path)
    observed = observed[:, ["g3"]].copy()
    observed.uns["spatialmapkit_feature_holdout"] = {
        "operation": "spatial_feature_holdout_prepare", "schema_version": 1,
        "dataset_id": "cell-fixture", "role": "evaluator_only_spatial_features",
        "feature_seed": 23, "holdout_fraction": 0.34,
        "training_feature_ids": ["g1", "g2"], "heldout_feature_ids": ["g3"],
        "mapping_input_forbidden": True}
    observed.write_h5ad(observed_path)
    config_path = _config(tmp_path, inputs, modality="rna", evidence="heldout_features",
        seed=37, replicates=3)
    config = load_random_null_config(config_path)

    inspection = inspect_random_null(config)
    result = evaluate_random_null(config)

    assert inspection["features"] == 1
    assert result["common_defined_features"] == 1
    assert np.isclose(result["method_score_common_features"], 1.0)
    assert result["transfer_values_exact"] is True
    assert result["null_distributions"]["uniform_injection"]["assignment_law"].startswith(
        "uniform injection from the full eligible reference pool")


def test_random_null_evaluation_rejects_mismatched_mapping_axis(tmp_path):
    inputs = _write_cell_case(tmp_path)
    mapping, prediction, manifest, reference, observed = inputs
    bad = json.loads(mapping.read_text())
    bad["assignments"][0]["spatial_id"] = "other"
    mapping.write_text(json.dumps(bad))
    config = load_random_null_config(_config(tmp_path, inputs, modality="protein",
        evidence="paired_measured_modality"))
    try:
        inspect_random_null(config)
    except Exception as exc:
        assert "mapping cell order" in str(exc)
    else:
        raise AssertionError("mismatched mapping IDs should fail closed")


def test_random_null_evaluation_requires_full_frozen_reference_axis(tmp_path):
    inputs = _write_cell_case(tmp_path)
    mapping, prediction, manifest, reference, observed = inputs
    reference_data = ad.read_h5ad(reference)
    reference_data = reference_data[:-1, :].copy()
    reference_data.write_h5ad(reference)
    config = load_random_null_config(_config(tmp_path, inputs, modality="protein",
        evidence="paired_measured_modality"))
    try:
        inspect_random_null(config)
    except Exception as exc:
        assert "reference cell axis/order" in str(exc)
    else:
        raise AssertionError("a narrowed reference axis must fail against the frozen split manifest")


def test_random_null_evaluation_audits_transferred_values_against_reference(tmp_path):
    inputs = _write_cell_case(tmp_path)
    mapping, prediction_path, manifest, reference, observed = inputs
    prediction = ad.read_h5ad(prediction_path)
    prediction.X[0, 0] = prediction.X[0, 0] + 1
    bad_prediction_path = tmp_path / "bad_prediction.h5ad"
    prediction.write_h5ad(bad_prediction_path)
    config_path = _config(tmp_path, inputs, modality="protein",
        evidence="paired_measured_modality")
    config_doc = json.loads(config_path.read_text())
    config_doc["prediction"] = str(bad_prediction_path)
    config_doc["output"] = str(tmp_path / "bad-null-report")
    bad_config_path = tmp_path / "bad-config.json"
    write_json(bad_config_path, config_doc)
    config = load_random_null_config(bad_config_path)
    try:
        evaluate_random_null(config)
    except Exception as exc:
        assert "differ from the selected original" in str(exc)
    else:
        raise AssertionError("modified transfer values should fail the source-value audit")


def test_random_null_operation_runs_through_shared_supervisor(tmp_path):
    inputs = _write_cell_case(tmp_path)
    config_path = _config(tmp_path, inputs, modality="protein",
        evidence="paired_measured_modality", seed=17, replicates=2)
    config_doc = json.loads(config_path.read_text())
    config_doc["output"] = str(tmp_path / "supervised-report")
    supervised_config = tmp_path / "supervised-config.json"
    write_json(supervised_config, config_doc)
    inspection = inspect_operation(supervised_config, operation="random_null_evaluation")
    assert inspection["metadata_only_preflight"] is True
    result = run_operation(supervised_config, operation="random_null_evaluation")
    assert result["status"] == "completed"
    assert result["operation"] == "random_null_evaluation"
    assert (tmp_path / "supervised-report.supervisor.json").is_file()
