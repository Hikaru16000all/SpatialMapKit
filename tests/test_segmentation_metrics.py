import numpy as np
import pytest

from spatialmapkit.errors import ContractError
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
