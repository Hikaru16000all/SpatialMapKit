"""Evaluator-only, ID-aligned measured-modality recovery with bounded dense blocks."""
from pathlib import Path

import anndata as ad
import h5py
import numpy as np
from scipy import sparse

from .errors import ContractError, ResourceLimit
from .evaluation import feature_metrics
from .matching import checked_ids


def _selected_row_storage_bytes(path, rows, n_features):
    """Estimate materialized selected rows from H5AD storage metadata only."""
    rows = np.asarray(rows, dtype=np.int64)
    with h5py.File(path, "r") as handle:
        matrix = handle["X"]
        encoding = matrix.attrs.get("encoding-type", "array")
        if isinstance(encoding, bytes):
            encoding = encoding.decode("utf-8")
        if encoding == "csr_matrix":
            indptr = matrix["indptr"]
            entries = int(np.sum(indptr[rows + 1] - indptr[rows], dtype=np.int64))
            return entries * (matrix["data"].dtype.itemsize + matrix["indices"].dtype.itemsize) + (len(rows) + 1) * indptr.dtype.itemsize
        if encoding == "csc_matrix":
            # Row selection from backed CSC may materialize the full sparse payload.
            return matrix["data"].size * (matrix["data"].dtype.itemsize + matrix["indices"].dtype.itemsize) + matrix["indptr"].size * matrix["indptr"].dtype.itemsize
        return len(rows) * n_features * matrix.dtype.itemsize


def _detection_metrics(observed, predicted):
    """Per-feature binary detection AP/AUROC using measured values as scores."""
    average_precision, auroc = [], []
    for column in range(observed.shape[1]):
        labels = observed[:, column] > 0
        scores = predicted[:, column]
        positives = int(labels.sum())
        negatives = len(labels) - positives
        if positives == 0 or negatives == 0:
            average_precision.append(None)
            auroc.append(None)
            continue
        order = np.argsort(-scores, kind="mergesort")
        ranked_scores, ranked_labels = scores[order], labels[order]
        ends = np.r_[np.flatnonzero(ranked_scores[1:] != ranked_scores[:-1]) + 1, len(labels)]
        cumulative_true = np.cumsum(ranked_labels, dtype=np.int64)[ends - 1]
        cumulative_seen = ends
        precision = cumulative_true / cumulative_seen
        recall_increment = np.diff(np.r_[0.0, cumulative_true / positives])
        average_precision.append(float(np.sum(precision * recall_increment)))
        # Mann-Whitney rank statistic with average ranks for tied prediction scores.
        starts = np.r_[0, ends[:-1]]
        average_ranks = (starts + 1 + ends) / 2.0
        group_positives = np.add.reduceat(ranked_labels.astype(np.int64), starts)
        positive_rank_sum = float(np.sum((len(labels) + 1 - average_ranks) * group_positives))
        auroc.append((positive_rank_sum - positives * (positives + 1) / 2) / (positives * negatives))
    return average_precision, auroc


def evaluate_modality(predicted_path, observed_path, *, evidence, block_features=64, memory_mib=512,
                      coverage_policy="exact"):
    if evidence not in {"paired_measured_modality", "heldout_features", "generated_auxiliary"}:
        raise ContractError("declare paired_measured_modality, heldout_features or generated_auxiliary evidence")
    if not isinstance(coverage_policy, str) or coverage_policy not in {"exact", "observed_subset"}:
        raise ContractError("coverage_policy must be exact or observed_subset")
    for name, value in (("block_features", block_features), ("memory_mib", memory_mib)):
        if not isinstance(value, int) or isinstance(value, bool) or value <= 0:
            raise ContractError(f"{name} must be a positive integer")
    predicted = ad.read_h5ad(predicted_path, backed="r")
    try:
        observed = ad.read_h5ad(observed_path, backed="r")
        try:
            transfer = predicted.uns.get("spatialmapkit_transfer", {})
            spot_task = transfer.get("task") == "spot_capacity"
            if "spatial_id" in predicted.obs:
                raw_pred_ids = predicted.obs["spatial_id"].tolist()
            else:
                raw_pred_ids = predicted.obs_names.tolist()
            if spot_task:
                if any(not isinstance(value, str) or not value for value in raw_pred_ids):
                    raise ContractError("spot prediction rows require nonempty spatial IDs")
                group_rows = {}
                for index, spatial_id in enumerate(raw_pred_ids):
                    group_rows.setdefault(spatial_id, []).append(index)
                declared_spatial_ids = transfer.get("expected_spatial_ids")
                if declared_spatial_ids is None:
                    pred_ids = tuple(group_rows)
                    groups = [group_rows[spatial_id] for spatial_id in pred_ids]
                else:
                    pred_ids = checked_ids(declared_spatial_ids, "declared spot IDs")
                    if not set(group_rows).issubset(pred_ids):
                        raise ContractError("assigned spot IDs are absent from declared spot axis")
                    groups = [group_rows.get(spatial_id, []) for spatial_id in pred_ids]
                if evidence != "generated_auxiliary":
                    raise ContractError("spot sums are generated auxiliary predictions; declare generated_auxiliary evidence")
                if (not transfer or bool(transfer.get("generated_values", True))
                        or transfer.get("value_semantics") != "selected_original_measurements"):
                    raise ContractError("spot aggregation requires disclosed original measured reference rows")
            else:
                pred_ids = checked_ids(raw_pred_ids, "predicted spatial IDs")
            if coverage_policy == "observed_subset" and spot_task:
                raise ContractError("observed_subset coverage applies only to cell mappings")
            truth_ids = checked_ids(observed.obs_names.tolist(), "observed spatial IDs")
            features = checked_ids(predicted.var_names.tolist(), "predicted features")
            truth_features = checked_ids(observed.var_names.tolist(), "observed features")
            if (not pred_ids or not truth_ids or not features or set(features) != set(truth_features)
                    or (coverage_policy == "exact" and set(pred_ids) != set(truth_ids))
                    or (coverage_policy == "observed_subset" and not set(truth_ids).issubset(pred_ids))):
                raise ContractError("modality evaluation requires identical feature IDs and either exact cell IDs or an explicitly declared observed subset")
            eval_ids = pred_ids if coverage_policy == "exact" else truth_ids
            if spot_task:
                sorted_prediction_rows = np.arange(predicted.n_obs, dtype=np.int64)
                prediction_restore_order = sorted_prediction_rows
            else:
                prediction_rows_by_id = {value: i for i, value in enumerate(raw_pred_ids)}
                selected_prediction_rows = np.asarray([prediction_rows_by_id[value] for value in eval_ids], dtype=np.int64)
                prediction_order = np.argsort(selected_prediction_rows)
                sorted_prediction_rows = selected_prediction_rows[prediction_order]
                prediction_restore_order = np.argsort(prediction_order)
            rows = {value: i for i, value in enumerate(truth_ids)}
            columns = {value: i for i, value in enumerate(truth_features)}
            row_order = [rows[value] for value in eval_ids]
            col_order = [columns[value] for value in features]
            prediction_rows = predicted.n_obs if spot_task else len(eval_ids)
            block_rows = prediction_rows
            if spot_task:
                block_rows += len(pred_ids)
            sorted_positions = np.argsort(row_order)
            sorted_truth_rows = np.asarray(row_order, dtype=np.int64)[sorted_positions]
            selected_prediction_bytes = _selected_row_storage_bytes(
                predicted_path, sorted_prediction_rows, len(features))
            selected_observation_bytes = _selected_row_storage_bytes(
                observed_path, sorted_truth_rows, len(features))
            block_bytes = block_rows * min(block_features, len(features)) * 64
            estimated = selected_prediction_bytes + selected_observation_bytes + block_bytes + 64 * 1024**2
            if estimated > memory_mib * 1024**2:
                raise ResourceLimit("modality evaluator estimate exceeds declared memory_mib; explicitly revise budget")
            sorted_rows = observed.X[sorted_truth_rows, :]
            observed_rows = sorted_rows[np.argsort(sorted_positions), :]
            selected_predictions = predicted[sorted_prediction_rows, :].X
            selected_predictions = selected_predictions[prediction_restore_order]
            if evidence == "paired_measured_modality" and (not transfer or bool(transfer.get("generated_values", True))
                    or transfer.get("value_semantics") != "selected_original_measurements"):
                raise ContractError("paired measured evaluation requires disclosed original-value transfer provenance")
            pearson, spearman, mse, average_precision, auroc = [], [], [], [], []
            for start in range(0, len(features), block_features):
                stop = min(start + block_features, len(features))
                x = selected_predictions[:, start:stop]
                y = observed_rows[:, col_order[start:stop]]
                x = np.asarray(x.toarray() if sparse.issparse(x) else x, dtype=float)
                y = np.asarray(y.toarray() if sparse.issparse(y) else y, dtype=float)
                if np.any(x < 0) or np.any(y < 0):
                    raise ContractError("measured-modality evaluation requires nonnegative input values")
                if spot_task:
                    x = np.vstack([x[rows, :].sum(axis=0) for rows in groups])
                metrics = feature_metrics(x, y)
                pearson.extend(metrics["pearson"])
                spearman.extend(metrics["spearman"])
                errors = np.mean((x - y) ** 2, axis=0)
                if not np.isfinite(errors).all():
                    raise ContractError("modality error overflow; no clipping or replacement")
                mse.extend(errors.tolist())
                block_ap, block_auroc = _detection_metrics(y, x)
                average_precision.extend(block_ap)
                auroc.extend(block_auroc)
            valid = [value for value in pearson if value is not None]
            valid_ap = [value for value in average_precision if value is not None]
            valid_auroc = [value for value in auroc if value is not None]
            return {"metric": "modality_feature_recovery", "evidence": evidence,
                "predicted": str(Path(predicted_path).resolve()), "observed": str(Path(observed_path).resolve()),
                "spatial_ids": list(pred_ids), "scored_spatial_ids": list(eval_ids),
                "feature_ids": list(features),
                "spatial_units": len(eval_ids), "prediction_spatial_units": len(pred_ids),
                "observed_spatial_units": len(truth_ids), "scored_spatial_units": len(eval_ids),
                "coverage_policy": coverage_policy,
                "coverage_of_predicted_units": len(eval_ids) / len(pred_ids),
                "unscored_prediction_units": len(pred_ids) - len(eval_ids),
                "task": "spot_capacity" if spot_task else transfer.get("task", "cell_unique"),
                "prediction_rows": int(prediction_rows),
                "prediction_aggregation": "sum selected reference measurements by spatial_id" if spot_task else "none",
                "pearson": pearson, "spearman": spearman, "feature_mse": mse,
                "detection_target": "observed_value_greater_than_zero",
                "detection_score": "predicted_nonnegative_measured_value",
                "average_precision": average_precision, "auroc": auroc,
                "detection_valid": len(valid_ap), "detection_total": len(features),
                "detection_undefined": len(features) - len(valid_ap),
                "mean_average_precision": float(np.mean(valid_ap)) if valid_ap else None,
                "mean_auroc": float(np.mean(valid_auroc)) if valid_auroc else None,
                "valid": len(valid), "total": len(features), "undefined": len(features) - len(valid),
                "mean_pearson": float(np.mean(valid)) if valid else None, "mse": float(np.mean(mse)),
                "alignment": ("complete stable cell and feature IDs; observed order explicitly aligned"
                    if coverage_policy == "exact" else
                    "all observed stable cell IDs explicitly aligned as a subset of predictions; no implicit intersection"),
                "prediction_value_semantics": ("sum_selected_original_measurements_by_spatial_id" if spot_task
                    else transfer.get("value_semantics", "external_prediction")),
                "prediction_generated_values_declared": True if spot_task else
                    (bool(transfer["generated_values"]) if "generated_values" in transfer else None),
                "provenance_verified_against_reference": False,
                "memory_mib": memory_mib, "estimated_working_bytes": estimated, "block_features": block_features,
                "claim": "feature recovery on declared evidence; not reference identity accuracy or independent biological replication"}
        finally:
            observed.file.close()
    finally:
        predicted.file.close()
