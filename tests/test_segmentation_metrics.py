import json
from pathlib import Path

import numpy as np
import pytest
from PIL import Image
from scipy import sparse

from spatialmapkit.errors import ContractError
from spatialmapkit.mcp_server import tools
from spatialmapkit.operations import declared_paths, operation_api
from spatialmapkit.runner import run_bounded
from spatialmapkit.segmentation_metrics import instance_segmentation_metrics


def test_instance_metrics_match_one_to_one_and_report_split_merge():
    observed = np.array([[1, 1, 2, 2], [1, 1, 2, 2], [0, 0, 0, 0]])
    predicted = np.array([[10, 10, 10, 10], [10, 10, 20, 20], [0, 0, 30, 0]])
    report = instance_segmentation_metrics(predicted, observed)
    assert (report["matched_instances"], report["false_positive_instances"],
            report["false_negative_instances"]) == (2, 1, 0)
    assert report["precision"] == pytest.approx(2 / 3)
    assert report["recall"] == 1
    assert report["mean_matched_iou"] == pytest.approx((2 / 3 + 1 / 2) / 2)
    assert report["observed_with_multiple_predictions"] == 1
    assert report["predictions_overlapping_multiple_observed"] == 1


def test_instance_metrics_keep_empty_denominators_undefined_and_reject_misalignment():
    blank = np.zeros((2, 2), dtype=int)
    report = instance_segmentation_metrics(blank, blank)
    assert report["precision"] is None and report["recall"] is None and report["f1"] is None
    assert report["mean_matched_iou"] is None
    with pytest.raises(ContractError, match="identical shape"):
        instance_segmentation_metrics(blank, np.zeros((3, 2), dtype=int))
    with pytest.raises(ContractError, match="nonnegative integer"):
        instance_segmentation_metrics(blank.astype(float), blank)
    with pytest.raises(ContractError, match="IoU threshold"):
        instance_segmentation_metrics(blank, blank, iou_threshold=0)


def test_instance_metrics_report_ambiguous_pixel_exclusion():
    observed = np.array([[1, 1, 0], [1, 1, 0]])
    predicted = np.array([[7, 7, 9], [7, 7, 0]])
    valid = np.array([[True, False, False], [True, True, True]])
    report = instance_segmentation_metrics(predicted, observed, valid_mask=valid)
    assert report["excluded_pixels"] == 2
    assert report["partially_excluded_observed"] == 1
    assert report["partially_excluded_predictions"] == 1
    assert report["fully_excluded_predictions"] == 1
    assert report["matched_instances"] == 1 and report["false_positive_instances"] == 0
    with pytest.raises(ContractError, match="valid_mask"):
        instance_segmentation_metrics(predicted, observed, valid_mask=np.ones((2, 3), dtype=int))


def test_registered_segmentation_evaluation_uses_declared_truth_and_excludes_ambiguous(tmp_path, monkeypatch):
    monkeypatch.setenv("PYTHONPATH", str(Path(__file__).resolve().parents[1] / "src"))
    predicted = np.array([[1, 1, 0], [1, 1, 2]], dtype=np.int32)
    sparse.save_npz(tmp_path / "prediction.npz", sparse.csr_matrix(predicted))
    Image.fromarray(np.array([[3, 3, 0], [3, 3, 0]], dtype=np.uint16)).save(tmp_path / "truth.tif")
    Image.fromarray(np.array([[0, 0, 0], [0, 0, 255]], dtype=np.uint8)).save(tmp_path / "ambiguous.png")
    config_path = tmp_path / "config.json"
    config_path.write_text(json.dumps({"schema_version": 1, "prediction": "prediction.npz", "truth": "truth.tif",
        "ambiguous_mask": "ambiguous.png", "output": "report", "truth_provenance": "manual annotation",
        "coordinate_system": "image pixels", "memory_mib": 128,
        "budget": {"memory_gib": 1, "disk_gib": 0.001, "threads": 1, "timeout_seconds": 30}}))
    load, inspect, worker = operation_api("segmentation_instance_evaluation")
    config = load(config_path)
    assert worker == "spatialmapkit.segmentation_evaluation_worker"
    assert set(declared_paths("segmentation_instance_evaluation", config)) == {
        config["prediction"], config["truth"], config["ambiguous_mask"], config["output"]}
    assert inspect(config)["registration_verified"] is False
    result = run_bounded(config_path, config, worker_module=worker, inspection=inspect(config))
    assert result["truth_provenance"] == "manual annotation"
    assert result["truth_independence_verified"] is False
    assert result["metrics"]["matched_instances"] == 1
    assert result["metrics"]["fully_excluded_predictions"] == 1
    assert json.loads((tmp_path / "report/result.json").read_text())["metrics"]["f1"] == 1
    schemas = {tool["name"]: tool for tool in tools()}
    assert "segmentation_instance_evaluation" in schemas["inspect_operation"]["inputSchema"]["properties"]["operation"]["enum"]
