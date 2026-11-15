"""Evaluator-only, ID-aligned measured-modality recovery with bounded dense blocks."""
from pathlib import Path

import anndata as ad
import h5py
import numpy as np
from scipy import sparse

from .errors import ContractError, ResourceLimit
from .evaluation import feature_metrics
from .matching import checked_ids


def _read_h5ad_feature_block(path, rows, columns):
    """Read selected rows and a bounded feature block, preserving sparsity."""
    with h5py.File(path, "r") as handle:
        matrix = handle["X"]
        encoding = matrix.attrs.get("encoding-type", "array")
        if isinstance(encoding, bytes):
            encoding = encoding.decode("utf-8")
        rows = np.asarray(rows, dtype=np.int64)
        columns = np.asarray(columns, dtype=np.int64)
        if encoding in {"csr_matrix", "csc_matrix"}:
            shape = tuple(matrix.attrs["shape"])
            indptr = matrix["indptr"]
            indices = matrix["indices"]
            data = matrix["data"]
            major_ids = rows if encoding == "csr_matrix" else columns
            minor_ids = columns if encoding == "csr_matrix" else rows
            minor_lut = {int(value): index for index, value in enumerate(minor_ids)}
            out_rows, out_columns, out_data = [], [], []
            for out_major, major in enumerate(major_ids):
                start, stop = int(indptr[major]), int(indptr[major + 1])
                source_minor = np.asarray(indices[start:stop], dtype=np.int64)
                mapped_minor = np.asarray([minor_lut.get(int(value), -1) for value in source_minor], dtype=np.int64)
                keep = mapped_minor >= 0
                if not np.any(keep):
                    continue
                values = np.asarray(data[start:stop])[keep]
                if encoding == "csr_matrix":
                    out_rows.extend([out_major] * len(values))
                    out_columns.extend(mapped_minor[keep].tolist())
                else:
                    out_rows.extend(mapped_minor[keep].tolist())
                    out_columns.extend([out_major] * len(values))
                out_data.extend(values.tolist())
            return sparse.csr_matrix((np.asarray(out_data, dtype=data.dtype),
                (out_rows, out_columns)), shape=(len(rows), len(columns)))
        unique_rows, row_inverse = np.unique(rows, return_inverse=True)
        if not len(unique_rows):
            return np.empty((0, len(columns)), dtype=matrix.dtype)
        block = np.column_stack([np.asarray(matrix[unique_rows, int(column)])
                                 for column in columns])
        return block[row_inverse]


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


def _sparse_detection_metrics(observed, predicted):
    """Exact per-feature AP/AUROC for sparse nonnegative score matrices."""
    observed = sparse.csc_matrix(observed)
    predicted = sparse.csc_matrix(predicted)
    average_precision, auroc = [], []
    n_rows, n_features = observed.shape
    for column in range(n_features):
        y = observed.getcol(column)
        x = predicted.getcol(column)
        y_rows, y_values = y.indices, y.data
        positives = int(np.count_nonzero(y_values > 0))
        negatives = n_rows - positives
        if positives == 0 or negatives == 0:
            average_precision.append(None)
            auroc.append(None)
            continue

        # Implicit zeros share one score group. Only nonzero predicted values
        # need sorting; this is equivalent to ranking the full dense vector.
        x_rows, x_values = x.indices, x.data
        nonzero = x_values != 0
        x_rows, x_values = x_rows[nonzero], x_values[nonzero]
        positive_rows = y_rows[y_values > 0]
        groups = []
        if len(x_rows):
            order = np.argsort(-x_values, kind="mergesort")
            x_rows, x_values = x_rows[order], x_values[order]
            ends = np.r_[np.flatnonzero(x_values[1:] != x_values[:-1]) + 1, len(x_values)]
            starts = np.r_[0, ends[:-1]]
            for start, end in zip(starts, ends):
                group_rows = x_rows[start:end]
                group_positive = np.intersect1d(group_rows, positive_rows, assume_unique=True).size
                groups.append((float(x_values[start]), len(group_rows), int(group_positive)))
        zero_count = n_rows - len(x_rows)
        zero_positive = positives - sum(item[2] for item in groups)
        if zero_count:
            groups.append((0.0, zero_count, zero_positive))
        groups.sort(key=lambda item: -item[0])
        seen = true = 0
        ap = 0.0
        positive_rank_sum = 0.0
        for _, group_size, group_positive in groups:
            average_rank = (seen + 1 + seen + group_size) / 2.0
            positive_rank_sum += (n_rows + 1 - average_rank) * group_positive
            seen += group_size
            true += group_positive
            if group_positive:
                ap += (true / seen) * (group_positive / positives)
        auc = (positive_rank_sum - positives * (positives + 1) / 2) / (positives * negatives)
        average_precision.append(ap)
        auroc.append(float(auc))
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
                if evidence not in {"generated_auxiliary", "heldout_features"}:
                    raise ContractError("spot aggregation requires generated_auxiliary or verified heldout_features evidence")
                if (not transfer or bool(transfer.get("generated_values", True))
                        or transfer.get("value_semantics") != "selected_original_measurements"):
                    raise ContractError("spot aggregation requires disclosed original measured reference rows")
            else:
                pred_ids = checked_ids(raw_pred_ids, "predicted spatial IDs")
            if coverage_policy == "observed_subset" and spot_task:
                raise ContractError("observed_subset coverage applies only to cell mappings")
            truth_ids = checked_ids(observed.obs_names.tolist(), "observed spatial IDs")
            prediction_features = checked_ids(predicted.var_names.tolist(), "predicted features")
            truth_features = checked_ids(observed.var_names.tolist(), "observed features")
            if spot_task and evidence == "heldout_features":
                feature_split = transfer.get("feature_holdout")
                truth_split = observed.uns.get("spatialmapkit_feature_holdout", {})
                if (not isinstance(feature_split, dict) or not isinstance(truth_split, dict)
                        or feature_split.get("operation") != "spatial_feature_holdout_prepare"
                        or truth_split.get("operation") != "spatial_feature_holdout_prepare"
                        or feature_split.get("schema_version") != 1
                        or truth_split.get("schema_version") != 1
                        or feature_split.get("role") != "mapping_input_spatial_training_features"
                        or truth_split.get("role") != "evaluator_only_spatial_features"
                        or bool(feature_split.get("mapping_input_forbidden", True))
                        or not bool(truth_split.get("mapping_input_forbidden", False))
                        or feature_split.get("dataset_id") != truth_split.get("dataset_id")
                        or feature_split.get("feature_seed") != truth_split.get("feature_seed")
                        or feature_split.get("holdout_fraction") != truth_split.get("holdout_fraction")
                        or list(feature_split.get("training_feature_ids", []))
                        != list(truth_split.get("training_feature_ids", []))):
                    raise ContractError("spot heldout_features evidence requires matching prepared split provenance")
                train_ids = checked_ids(feature_split.get("training_feature_ids", []), "training feature IDs")
                heldout_ids = checked_ids(feature_split.get("heldout_feature_ids", []), "heldout feature IDs")
                truth_heldout_ids = checked_ids(truth_split.get("heldout_feature_ids", []),
                                                "evaluator heldout feature IDs")
                if (set(train_ids).intersection(heldout_ids)
                        or set(heldout_ids) != set(truth_heldout_ids)
                        or set(heldout_ids) != set(truth_features)
                        or not set(heldout_ids).issubset(prediction_features)):
                    raise ContractError("heldout feature axes overlap training features or differ from evaluator measurements")
                assignment = predicted.uns.get("spatialmapkit_assignment", {})
                method_features = list(assignment.get("training_features",
                    assignment.get("shared_features", [])))
                if not method_features or not set(method_features).issubset(train_ids):
                    raise ContractError("method training features are missing or extend beyond the frozen training feature split")
                features = truth_features
            else:
                features = prediction_features
                if set(features) != set(truth_features):
                    raise ContractError("no silent intersection: modality evaluation requires identical feature IDs unless a verified spot feature holdout is declared")
            if (not pred_ids or not truth_ids or not features
                    or (coverage_policy == "exact" and set(pred_ids) != set(truth_ids))
                    or (coverage_policy == "observed_subset" and not set(truth_ids).issubset(pred_ids))):
                raise ContractError("modality evaluation requires exact spatial IDs or an explicitly declared cell subset")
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
            prediction_columns_by_id = {value: i for i, value in enumerate(prediction_features)}
            row_order = [rows[value] for value in eval_ids]
            col_order = [columns[value] for value in features]
            prediction_feature_order = [prediction_columns_by_id[value] for value in features]
            prediction_rows = predicted.n_obs if spot_task else len(eval_ids)
            block_rows = prediction_rows
            if spot_task:
                block_rows += len(pred_ids)
            sorted_positions = np.argsort(row_order)
            sorted_truth_rows = np.asarray(row_order, dtype=np.int64)[sorted_positions]
            feature_block = min(block_features, len(features))
            # Sparse inputs are read by feature block and only this bounded
            # block is densified for correlation/MSE. Worst-case density is
            # used so the preflight does not depend on sparsity assumptions.
            dense_block_bytes = block_rows * feature_block * 8 * 2
            sparse_index_bytes = (prediction_rows + len(eval_ids)) * feature_block * 16
            metric_workspace_bytes = (prediction_rows + len(eval_ids)) * feature_block * 16
            estimated = dense_block_bytes + sparse_index_bytes + metric_workspace_bytes + 64 * 1024**2
            if estimated > memory_mib * 1024**2:
                raise ResourceLimit("modality evaluator estimate exceeds declared memory_mib; explicitly revise budget")
            if evidence == "paired_measured_modality" and (not transfer or bool(transfer.get("generated_values", True))
                    or transfer.get("value_semantics") != "selected_original_measurements"):
                raise ContractError("paired measured evaluation requires disclosed original-value transfer provenance")
            pearson, spearman, mse, average_precision, auroc = [], [], [], [], []
            for start in range(0, len(features), block_features):
                stop = min(start + block_features, len(features))
                prediction_columns = np.asarray(prediction_feature_order[start:stop], dtype=np.int64)
                truth_columns = np.asarray(col_order[start:stop], dtype=np.int64)
                sparse_x = _read_h5ad_feature_block(predicted_path, sorted_prediction_rows, prediction_columns)
                sparse_x = sparse_x[prediction_restore_order]
                sparse_y = _read_h5ad_feature_block(observed_path, sorted_truth_rows, truth_columns)
                sparse_y = sparse_y[np.argsort(sorted_positions)]
                if (sparse.issparse(sparse_x) and np.any(sparse_x.data < 0)) or (
                        sparse.issparse(sparse_y) and np.any(sparse_y.data < 0)):
                    raise ContractError("measured-modality evaluation requires nonnegative input values")
                metric_x = sparse_x
                if spot_task:
                    metric_x = sparse.vstack([
                        metric_x[rows, :].sum(axis=0) if rows else sparse.csr_matrix((1, metric_x.shape[1]))
                        for rows in groups
                    ], format="csr")
                x = np.asarray(metric_x.toarray() if sparse.issparse(metric_x) else metric_x, dtype=float)
                y = np.asarray(sparse_y.toarray() if sparse.issparse(sparse_y) else sparse_y, dtype=float)
                metrics = feature_metrics(x, y)
                pearson.extend(metrics["pearson"])
                spearman.extend(metrics["spearman"])
                errors = np.mean((x - y) ** 2, axis=0)
                if not np.isfinite(errors).all():
                    raise ContractError("modality error overflow; no clipping or replacement")
                mse.extend(errors.tolist())
                block_ap, block_auroc = _sparse_detection_metrics(sparse_y, metric_x)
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
