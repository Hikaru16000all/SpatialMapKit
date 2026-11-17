import json

import anndata as ad
import numpy as np
import pandas as pd
from scipy import sparse

from spatialmapkit.operations import operation_api
from spatialmapkit.paired_assignment_transfer import (
    inspect_assignment_transfer,
    load_assignment_transfer_config,
    transfer_completed_assignment,
)


def test_transfer_reuses_completed_unique_assignment_and_preserves_source_values(tmp_path):
    query_ids = ["q1", "q2"]
    mapping_path = tmp_path / "mapping.json"
    mapping_path.write_text(json.dumps({"task": "cell_unique", "assignments": [
        {"spatial_id": "q1", "reference_id": "r3", "score": 0.8},
        {"spatial_id": "q2", "reference_id": "r1", "score": 0.7}],
        "provenance": {"method": "pearson"}}))
    manifest = tmp_path / "query.json"
    manifest.write_text(json.dumps({"schema_version": 1,
        "status": "frozen_coordinate_only_split", "task": "cell_unique",
        "query_sample_size": 2, "query_ids": query_ids}))
    reference_path = tmp_path / "protein.h5ad"
    reference = ad.AnnData(X=sparse.csr_matrix([[1, 10], [2, 20], [3, 30]]),
        obs=pd.DataFrame(index=["r1", "r2", "r3"]),
        var=pd.DataFrame(index=["p1", "p2"]))
    reference.write_h5ad(reference_path)
    config_path = tmp_path / "transfer.json"
    output = tmp_path / "transfer"
    config_path.write_text(json.dumps({"schema_version": 1,
        "mapping": str(mapping_path), "query_manifest": str(manifest),
        "paired_modality": str(reference_path), "modality": "protein",
        "output": str(output), "budget": {"memory_gib": 2, "disk_gib": 0.1,
            "threads": 1, "timeout_seconds": 60, "max_output_gib": 0.1}}))
    config = load_assignment_transfer_config(config_path)
    loader, inspector, worker = operation_api("paired_assignment_transfer")
    assert loader(config_path)["modality"] == "protein"
    assert worker == "spatialmapkit.paired_assignment_transfer_worker"
    assert inspector(config)["evaluator_truth_read"] is False
    assert inspect_assignment_transfer(config)["assignments"] == 2
    result = transfer_completed_assignment(config)
    assert result["all_values_and_axes_exact"]
    prediction = ad.read_h5ad(result["prediction"])
    assert prediction.obs["spatial_id"].tolist() == query_ids
    assert prediction.obs["reference_id"].tolist() == ["r3", "r1"]
    np.testing.assert_array_equal(prediction.X.toarray(), [[3, 30], [1, 10]])


def test_transfer_rejects_mapping_axis_mismatch(tmp_path):
    mapping_path = tmp_path / "mapping.json"
    mapping_path.write_text(json.dumps({"task": "cell_unique", "assignments": [
        {"spatial_id": "other", "reference_id": "r1", "score": 1.0}]}))
    manifest = tmp_path / "query.json"
    manifest.write_text(json.dumps({"schema_version": 1,
        "status": "frozen_coordinate_only_split", "task": "cell_unique",
        "query_sample_size": 1, "query_ids": ["q1"]}))
    reference_path = tmp_path / "protein.h5ad"
    ad.AnnData(X=sparse.csr_matrix([[1]]), obs=pd.DataFrame(index=["r1"]),
        var=pd.DataFrame(index=["p1"])).write_h5ad(reference_path)
    config = {"mapping": str(mapping_path), "query_manifest": str(manifest),
        "paired_modality": str(reference_path), "modality": "protein",
        "output": str(tmp_path / "out"),
        "budget": {"memory_gib": 2, "disk_gib": 0.1, "threads": 1,
            "timeout_seconds": 60, "max_output_gib": 0.1}}
    try:
        inspect_assignment_transfer(config)
    except Exception as exc:
        assert "differs from the frozen query" in str(exc)
    else:
        raise AssertionError("mapping query axis mismatch should be rejected")


def test_transfer_accepts_frozen_slidetags_split_manifest(tmp_path):
    mapping_path = tmp_path / "mapping.json"
    mapping_path.write_text(json.dumps({"task": "cell_unique", "assignments": [
        {"spatial_id": "q1", "reference_id": "r1", "score": 0.8},
        {"spatial_id": "q2", "reference_id": "r2", "score": 0.7}]}))
    manifest = tmp_path / "slidetags_manifest.json"
    manifest.write_text(json.dumps({"schema_version": 1, "status": "completed",
        "task": "cell_unique", "operation": "slidetags_split_prepare",
        "query_cell_ids": ["q1", "q2"], "identity_truth": False,
        "input_truth_separate_files": True}))
    reference_path = tmp_path / "atac.h5ad"
    ad.AnnData(X=sparse.csr_matrix([[1], [2]]),
        obs=pd.DataFrame(index=["r1", "r2"]), var=pd.DataFrame(index=["p1"])).write_h5ad(reference_path)
    config = {"mapping": str(mapping_path), "query_manifest": str(manifest),
        "paired_modality": str(reference_path), "modality": "atac",
        "output": str(tmp_path / "transfer"),
        "budget": {"memory_gib": 2, "disk_gib": 0.1, "threads": 1,
            "timeout_seconds": 60, "max_output_gib": 0.1}}

    result = inspect_assignment_transfer(config)

    assert result["assignments"] == 2
    assert result["all_selected_references_present"] is True
    assert result["evaluator_truth_read"] is False
