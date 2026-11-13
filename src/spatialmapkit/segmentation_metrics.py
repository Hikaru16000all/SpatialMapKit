"""Independent, instance-level segmentation quality measurements."""
import numpy as np
from scipy import sparse
from scipy.sparse.csgraph import maximum_bipartite_matching

from .errors import ContractError


def instance_segmentation_metrics(predicted, observed, *, iou_threshold=0.5, valid_mask=None):
    """Compare aligned integer instance masks without rescaling or relabeling inputs.

    Zero is background. If provided, valid_mask marks pixels included in the
    comparison. The maximum-cardinality one-to-one matching uses only
    pairs meeting the declared IoU threshold; split/merge counts use any
    positive pixel overlap and are descriptive, not extra matched objects.
    """
    predicted, observed = np.asarray(predicted), np.asarray(observed)
    if (predicted.ndim != 2 or observed.ndim != 2 or predicted.shape != observed.shape
            or not predicted.size):
        raise ContractError("segmentation masks must be nonempty aligned 2-D arrays of identical shape")
    for mask in (predicted, observed):
        if not np.issubdtype(mask.dtype, np.integer) or np.any(mask < 0):
            raise ContractError("segmentation masks must contain nonnegative integer instance IDs")
    if (not isinstance(iou_threshold, (int, float)) or isinstance(iou_threshold, bool)
            or not np.isfinite(iou_threshold) or not 0 < iou_threshold <= 1):
        raise ContractError("IoU threshold must be finite and in (0, 1]")

    excluded_pixels = 0
    partially_excluded_true = partially_excluded_pred = 0
    fully_excluded_true = fully_excluded_pred = 0
    if valid_mask is not None:
        valid_mask = np.asarray(valid_mask)
        if valid_mask.shape != observed.shape or valid_mask.dtype != np.bool_ or not valid_mask.any():
            raise ContractError("valid_mask must be a matching nonempty boolean mask with at least one valid pixel")
        excluded_pixels = int((~valid_mask).sum())
        def exclusion_counts(mask):
            inside = np.unique(mask[valid_mask])
            outside = np.unique(mask[~valid_mask])
            inside, outside = inside[inside != 0], outside[outside != 0]
            return int(np.intersect1d(inside, outside).size), int(np.setdiff1d(outside, inside).size)
        partially_excluded_true, fully_excluded_true = exclusion_counts(observed)
        partially_excluded_pred, fully_excluded_pred = exclusion_counts(predicted)
        observed = np.where(valid_mask, observed, 0)
        predicted = np.where(valid_mask, predicted, 0)

    true_ids, true_inverse, true_area = np.unique(observed, return_inverse=True, return_counts=True)
    pred_ids, pred_inverse, pred_area = np.unique(predicted, return_inverse=True, return_counts=True)
    true_inverse, pred_inverse = true_inverse.ravel(), pred_inverse.ravel()
    foreground = (observed.ravel() > 0) & (predicted.ravel() > 0)
    pairs, intersections = np.unique(np.column_stack((true_inverse[foreground], pred_inverse[foreground])),
                                     axis=0, return_counts=True)
    true_nonzero = np.flatnonzero(true_ids != 0)
    pred_nonzero = np.flatnonzero(pred_ids != 0)
    n_true, n_pred = len(true_nonzero), len(pred_nonzero)
    true_lookup = np.full(len(true_ids), -1, dtype=np.int64)
    pred_lookup = np.full(len(pred_ids), -1, dtype=np.int64)
    true_lookup[true_nonzero] = np.arange(n_true)
    pred_lookup[pred_nonzero] = np.arange(n_pred)
    rows, cols = true_lookup[pairs[:, 0]], pred_lookup[pairs[:, 1]]
    unions = true_area[pairs[:, 0]] + pred_area[pairs[:, 1]] - intersections
    ious = intersections / unions
    eligible = ious >= iou_threshold
    graph = sparse.csr_matrix((np.ones(np.count_nonzero(eligible), dtype=np.int8),
                               (rows[eligible], cols[eligible])), shape=(n_true, n_pred))
    assignment = maximum_bipartite_matching(graph, perm_type="column") if n_true and n_pred else np.full(n_true, -1)
    matched_rows = np.flatnonzero(assignment >= 0)
    matched = len(matched_rows)
    iou_lookup = {(int(row), int(col)): float(iou) for row, col, iou in zip(rows, cols, ious)}
    matched_ious = [iou_lookup[(int(row), int(assignment[row]))] for row in matched_rows]
    precision = matched / n_pred if n_pred else None
    recall = matched / n_true if n_true else None
    f1 = (2 * precision * recall / (precision + recall) if precision + recall else 0.0) \
        if precision is not None and recall is not None else None
    return {"metric": "instance_segmentation", "iou_threshold": float(iou_threshold),
            "observed_instances": n_true, "predicted_instances": n_pred, "matched_instances": matched,
            "false_positive_instances": n_pred - matched, "false_negative_instances": n_true - matched,
            "precision": precision, "recall": recall, "f1": f1,
            "mean_matched_iou": float(np.mean(matched_ious)) if matched_ious else None,
            "excluded_pixels": excluded_pixels, "partially_excluded_observed": partially_excluded_true,
            "partially_excluded_predictions": partially_excluded_pred,
            "fully_excluded_observed": fully_excluded_true, "fully_excluded_predictions": fully_excluded_pred,
            "observed_with_multiple_predictions": int(np.count_nonzero(np.bincount(rows, minlength=n_true) > 1)),
            "predictions_overlapping_multiple_observed": int(np.count_nonzero(np.bincount(cols, minlength=n_pred) > 1)),
            "matching": "maximum-cardinality one-to-one among pairs at or above IoU threshold",
            "overlap_diagnostics": "counts include any positive overlap; not a separate boundary-quality metric",
            "claim": "instance agreement on the supplied aligned masks; independence and image registration require source evidence"}
