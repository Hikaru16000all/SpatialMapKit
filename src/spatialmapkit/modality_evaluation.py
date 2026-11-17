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
        # h5py permits only one fancy-indexed axis, and requires that axis
        # to be increasing. Read bounded columns per selected row, then
        # restore the caller's requested feature order in memory.
        order = np.argsort(columns)
        sorted_columns = columns[order]
        restore = np.argsort(order)
        result = np.empty((len(rows), len(columns)), dtype=matrix.dtype)
        for index, row in enumerate(rows):
            result[index] = np.asarray(matrix[int(row), sorted_columns])[restore]
        return result


def _csr_cache_estimate(path):
    """Conservative upper bound for caching selected CSR rows as CSC."""
    with h5py.File(path, "r") as handle:
        matrix = handle["X"]
        encoding = matrix.attrs.get("encoding-type", "array")
        if isinstance(encoding, bytes):
            encoding = encoding.decode("utf-8")
        if encoding != "csr_matrix":
            return None
        stored_bytes = sum(matrix[key].size * matrix[key].dtype.itemsize
                           for key in ("data", "indices", "indptr"))
        n_features = int(matrix.attrs["shape"][1])
        return int(stored_bytes * 4 + (n_features + 1) * 16)


def _csc_cache_estimate(path):
    """Conservatively estimate one selected matrix materialized for repeated feature slicing."""
    with h5py.File(path, "r") as handle:
        matrix = handle["X"]
        encoding = matrix.attrs.get("encoding-type", "array")
        if isinstance(encoding, bytes):
            encoding = encoding.decode("utf-8")
        if encoding not in {"csr_matrix", "csc_matrix"}:
            return None
        stored_bytes = sum(matrix[key].size * matrix[key].dtype.itemsize
                           for key in ("data", "indices", "indptr"))
        n_features = int(matrix.attrs["shape"][1])
        multiplier = 2 if encoding == "csc_matrix" else 4
        return int(stored_bytes * multiplier + (n_features + 1) * 16)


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
    if observed.shape != predicted.shape:
        raise ContractError("sparse detection matrices must have identical shapes")
    observed.sum_duplicates()
    observed.eliminate_zeros()
    predicted.sum_duplicates()
    predicted.eliminate_zeros()
    n_rows, n_features = observed.shape

    # Match observed positives to predicted nonzero entries by a sorted linear
    # key. This avoids constructing two SciPy column slices for every feature.
    truth_counts = np.diff(observed.indptr).astype(np.int64, copy=False)
    truth_positive = observed.data > 0
    truth_rows = observed.indices[truth_positive]
    truth_columns = np.repeat(np.arange(n_features, dtype=np.int64), truth_counts)[truth_positive]
    truth_keys = truth_columns * n_rows + truth_rows

    pred_counts = np.diff(predicted.indptr).astype(np.int64, copy=False)
    pred_rows = predicted.indices
    pred_columns = np.repeat(np.arange(n_features, dtype=np.int64), pred_counts)
    pred_values = predicted.data
    pred_nonzero = pred_values != 0
    pred_rows, pred_columns, pred_values = (pred_rows[pred_nonzero], pred_columns[pred_nonzero],
                                             pred_values[pred_nonzero])
    positives_at_pred = np.zeros(len(pred_values), dtype=bool)
    if len(pred_values) and len(truth_keys):
        pred_keys = pred_columns * n_rows + pred_rows
        locations = np.searchsorted(truth_keys, pred_keys)
        inside = locations < len(truth_keys)
        positives_at_pred[inside] = truth_keys[locations[inside]] == pred_keys[inside]

    positives = np.bincount(truth_columns, minlength=n_features).astype(np.int64, copy=False)
    negatives = n_rows - positives
    valid = (positives > 0) & (negatives > 0)
    average_precision = np.full(n_features, np.nan, dtype=float)
    auroc = np.full(n_features, np.nan, dtype=float)
    valid_columns = np.flatnonzero(valid)
    if not len(valid_columns):
        return [None] * n_features, [None] * n_features

    # Stable within-column descending score order; equal scores become one
    # group, preserving exact tie semantics. Explicit stored zeros were removed
    # above and are accounted for as one implicit-zero group per feature.
    order = np.lexsort((-pred_values, pred_columns))
    columns = pred_columns[order]
    scores = pred_values[order]
    positive_flags = positives_at_pred[order]
    nonzero_group_starts = (np.r_[0, np.flatnonzero((columns[1:] != columns[:-1]) |
                                                    (scores[1:] != scores[:-1])) + 1]
                            if len(columns) else np.empty(0, dtype=np.int64))
    if len(nonzero_group_starts):
        group_ends = np.r_[nonzero_group_starts[1:], len(columns)]
        group_columns = columns[nonzero_group_starts]
        group_sizes = (group_ends - nonzero_group_starts).astype(np.int64)
        group_true = np.add.reduceat(positive_flags.astype(np.int64), nonzero_group_starts)
    else:
        group_columns = np.empty(0, dtype=np.int64)
        group_sizes = np.empty(0, dtype=np.int64)
        group_true = np.empty(0, dtype=np.int64)

    # Keep only positive/negative-class columns. The zero-score group includes
    # every omitted prediction and is tied with any explicit zero scores.
    keep = valid[group_columns] if len(group_columns) else np.zeros(0, dtype=bool)
    group_columns, group_sizes, group_true = (group_columns[keep], group_sizes[keep], group_true[keep])
    valid_positives = positives[valid_columns]
    valid_negatives = negatives[valid_columns]
    nonzero_sizes = np.bincount(group_columns, weights=group_sizes, minlength=n_features).astype(np.int64)
    nonzero_true = np.bincount(group_columns, weights=group_true, minlength=n_features).astype(np.int64)
    zero_sizes = n_rows - nonzero_sizes[valid_columns]
    zero_true = valid_positives - nonzero_true[valid_columns]
    nonzero_groups_per_column = np.bincount(group_columns, minlength=n_features)[valid_columns]

    # Segment cumulative counts use one vector cumsum and subtract each
    # feature's preceding total, avoiding a Python loop over up to 882k columns.
    group_count = len(group_columns)
    if group_count:
        cumulative_size = np.cumsum(group_sizes, dtype=np.int64)
        cumulative_true = np.cumsum(group_true, dtype=np.int64)
        group_feature_index = np.repeat(np.arange(len(valid_columns), dtype=np.int64),
                                        nonzero_groups_per_column)
        cumulative_size -= np.repeat(np.r_[0, np.cumsum(nonzero_sizes[valid_columns])[:-1]],
                                     nonzero_groups_per_column)
        cumulative_true -= np.repeat(np.r_[0, np.cumsum(nonzero_true[valid_columns])[:-1]],
                                     nonzero_groups_per_column)
        # Segment positions are descending-score ranks. Their tie-adjusted
        # bottom ranks provide the Mann-Whitney statistic for AUROC.
        feature_n = n_rows
        avg_rank = cumulative_size - group_sizes / 2.0 + 0.5
        auc_weight = (feature_n + 1 - avg_rank) * group_true
        auc_sum = np.bincount(group_feature_index, weights=auc_weight, minlength=len(valid_columns))
        ap_increment = np.divide(cumulative_true, cumulative_size, out=np.zeros(group_count, dtype=float),
                                 where=cumulative_size != 0) * np.divide(
                                     group_true, np.repeat(valid_positives, nonzero_groups_per_column))
        ap_sum = np.bincount(group_feature_index, weights=ap_increment, minlength=len(valid_columns))
    else:
        auc_sum = np.zeros(len(valid_columns), dtype=float)
        ap_sum = np.zeros(len(valid_columns), dtype=float)

    has_zero = zero_sizes > 0
    zero_rank = nonzero_sizes[valid_columns] + (zero_sizes + 1) / 2.0
    auc_sum += np.where(has_zero, (n_rows + 1 - zero_rank) * zero_true, 0.0)
    cumulative_true_with_zero = valid_positives
    cumulative_size_with_zero = n_rows
    ap_sum += np.where(has_zero, (cumulative_true_with_zero / cumulative_size_with_zero) *
                       (zero_true / valid_positives), 0.0)
    auc_values = (auc_sum - valid_positives * (valid_positives + 1) / 2.0) / (valid_positives * valid_negatives)
    average_precision[valid_columns] = ap_sum
    auroc[valid_columns] = auc_values
    return ([float(value) if np.isfinite(value) else None for value in average_precision],
            [float(value) if np.isfinite(value) else None for value in auroc])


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
                    raise ContractError("spot sums require generated_auxiliary evidence or a frozen heldout_features evaluation")
                if (not transfer or bool(transfer.get("generated_values", True))
                        or transfer.get("value_semantics") != "selected_original_measurements"):
                    raise ContractError("spot aggregation requires disclosed original measured reference rows")
                if evidence == "heldout_features" and not isinstance(transfer.get("feature_holdout"), dict):
                    split = observed.uns.get("spatialmapkit_feature_split")
                    matching_features = transfer.get("matching_features", [])
                    heldout_features = transfer.get("heldout_features", [])
                    observed_matching = split.get("matching_features", []) if isinstance(split, dict) else []
                    observed_heldout = split.get("heldout_features", []) if isinstance(split, dict) else []
                    sequence_types = (list, tuple, np.ndarray)
                    if (not isinstance(split, dict)
                            or split.get("role") != "evaluator_only_spatial_rna"
                            or split.get("split_id") != transfer.get("feature_split_id")
                            or transfer.get("feature_split_role") != "paired_reference_rna_transfer_only"
                            or not isinstance(matching_features, sequence_types)
                            or not isinstance(heldout_features, sequence_types)
                            or not isinstance(observed_matching, sequence_types)
                            or not isinstance(observed_heldout, sequence_types)
                            or set(map(str, predicted.var_names)) != set(map(str, heldout_features))
                            or list(map(str, observed_heldout)) != list(map(str, heldout_features))
                            or list(map(str, observed_matching)) != list(map(str, matching_features))
                            or set(map(str, matching_features)) & set(map(str, heldout_features))):
                        raise ContractError("spot heldout_features evaluation requires matching frozen split metadata on transferred and evaluator-only inputs")
            else:
                pred_ids = checked_ids(raw_pred_ids, "predicted spatial IDs")
            if coverage_policy == "observed_subset" and spot_task:
                raise ContractError("observed_subset coverage applies only to cell mappings")
            truth_ids = checked_ids(observed.obs_names.tolist(), "observed spatial IDs")
            prediction_features = checked_ids(predicted.var_names.tolist(), "predicted features")
            truth_features = checked_ids(observed.var_names.tolist(), "observed features")
            prediction_feature_order = None
            feature_holdout = transfer.get("feature_holdout")
            truth_holdout = observed.uns.get("spatialmapkit_feature_holdout", {})
            if evidence == "heldout_features" and isinstance(feature_holdout, dict):
                if not isinstance(truth_holdout, dict):
                    raise ContractError("heldout feature evaluator metadata is missing")
                training_ids = checked_ids(feature_holdout.get("training_feature_ids", []),
                                           "training feature IDs")
                heldout_ids = checked_ids(feature_holdout.get("heldout_feature_ids", []),
                                          "heldout feature IDs")
                truth_training_ids = checked_ids(truth_holdout.get("training_feature_ids", []),
                                                 "evaluator training feature IDs")
                truth_heldout_ids = checked_ids(truth_holdout.get("heldout_feature_ids", []),
                                                "evaluator heldout feature IDs")
                assignment = predicted.uns.get("spatialmapkit_assignment", {})
                method_features = assignment.get("shared_features", [])
                method_features = (list(map(str, method_features))
                                   if isinstance(method_features, (list, tuple, np.ndarray)) else [])
                if (feature_holdout.get("operation") != "spatial_feature_holdout_prepare"
                        or truth_holdout.get("operation") != "spatial_feature_holdout_prepare"
                        or feature_holdout.get("schema_version") != 1
                        or truth_holdout.get("schema_version") != 1
                        or feature_holdout.get("role") != "mapping_input_spatial_training_features"
                        or truth_holdout.get("role") != "evaluator_only_spatial_features"
                        or bool(feature_holdout.get("mapping_input_forbidden", True))
                        or not bool(truth_holdout.get("mapping_input_forbidden", False))
                        or feature_holdout.get("dataset_id") != truth_holdout.get("dataset_id")
                        or feature_holdout.get("feature_seed") != truth_holdout.get("feature_seed")
                        or feature_holdout.get("holdout_fraction") != truth_holdout.get("holdout_fraction")
                        or training_ids != truth_training_ids
                        or heldout_ids != truth_heldout_ids
                        or set(training_ids).intersection(heldout_ids)
                        or set(heldout_ids) != set(truth_features)
                        or not set(heldout_ids).issubset(prediction_features)
                        or not method_features
                        or not set(method_features).issubset(training_ids)):
                    raise ContractError("heldout feature evaluation requires matching frozen mapping and evaluator split provenance")
                features = truth_features
                prediction_columns_by_id = {value: i for i, value in enumerate(prediction_features)}
                prediction_feature_order = [prediction_columns_by_id[value] for value in features]
            elif evidence == "heldout_features" and not spot_task:
                raise ContractError("cell heldout feature evaluation requires frozen mapping and evaluator split provenance")
            else:
                features = prediction_features
                if set(features) != set(truth_features):
                    raise ContractError("modality evaluation requires identical feature IDs unless a verified heldout feature split is declared")
            if (not pred_ids or not truth_ids or not features
                    or (coverage_policy == "exact" and set(pred_ids) != set(truth_ids))
                    or (coverage_policy == "observed_subset" and not set(truth_ids).issubset(pred_ids))):
                raise ContractError("modality evaluation requires exact spatial IDs or an explicitly declared observed subset")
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
            if prediction_feature_order is None:
                prediction_feature_order = list(range(len(features)))
            row_order = [rows[value] for value in eval_ids]
            col_order = [columns[value] for value in features]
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
            truth_cache_estimate = _csr_cache_estimate(observed_path)
            use_truth_cache = (truth_cache_estimate is not None and len(features) > feature_block
                               and estimated + truth_cache_estimate <= memory_mib * 1024**2)
            if use_truth_cache:
                # The truth is CSR: scanning every selected row for every
                # feature block repeats the entire sparse matrix thousands of
                # times on peak-scale ATAC. Read those rows once, then slice
                # the same values by column from CSC. No features are dropped.
                truth_cache = observed.X[sorted_truth_rows, :].tocsc()
                truth_cache.sum_duplicates()
                estimated += truth_cache_estimate
            else:
                truth_cache = None
            prediction_cache_estimate = _csc_cache_estimate(predicted_path)
            use_prediction_cache = (prediction_cache_estimate is not None and len(features) > feature_block
                                    and estimated + prediction_cache_estimate <= memory_mib * 1024**2)
            if use_prediction_cache:
                # Materialize the selected predictions once. Reopening the CSC
                # H5AD for every feature block repeatedly decodes/indexes its
                # compressed arrays and rebuilds row lookup tables.
                prediction_cache = sparse.csc_matrix(predicted.X[sorted_prediction_rows, :])
                prediction_cache.sum_duplicates()
                estimated += prediction_cache_estimate
            else:
                prediction_cache = None
            pearson, spearman, mse, average_precision, auroc = [], [], [], [], []
            for start in range(0, len(features), block_features):
                stop = min(start + block_features, len(features))
                prediction_columns = np.asarray(prediction_feature_order[start:stop], dtype=np.int64)
                truth_columns = np.asarray(col_order[start:stop], dtype=np.int64)
                sparse_x = (prediction_cache[:, prediction_columns] if prediction_cache is not None else
                            _read_h5ad_feature_block(predicted_path, sorted_prediction_rows, prediction_columns))
                sparse_x = sparse_x[prediction_restore_order]
                sparse_y = (truth_cache[:, truth_columns] if truth_cache is not None else
                            _read_h5ad_feature_block(observed_path, sorted_truth_rows, truth_columns))
                sparse_y = sparse_y[np.argsort(sorted_positions)]
                if (sparse.issparse(sparse_x) and np.any(sparse_x.data < 0)) or (
                        sparse.issparse(sparse_y) and np.any(sparse_y.data < 0)):
                    raise ContractError("measured-modality evaluation requires nonnegative input values")
                metric_x = sparse_x
                if spot_task:
                    summed_rows = []
                    for rows in groups:
                        if not rows:
                            summed_rows.append(sparse.csr_matrix((1, metric_x.shape[1])))
                        else:
                            row_sum = metric_x[rows, :].sum(axis=0)
                            if not sparse.issparse(row_sum):
                                row_sum = sparse.csr_matrix(np.asarray(row_sum).reshape(1, -1))
                            summed_rows.append(row_sum)
                    metric_x = sparse.vstack(summed_rows, format="csr")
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
                "feature_split_id": (transfer.get("feature_split_id") if spot_task and evidence == "heldout_features" else None),
                "feature_holdout_dataset_id": (feature_holdout.get("dataset_id")
                    if evidence == "heldout_features" and isinstance(feature_holdout, dict) else None),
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
                "truth_read_strategy": "selected_csr_rows_cached_as_csc" if use_truth_cache else "bounded_feature_blocks",
                "prediction_read_strategy": ("selected_matrix_cached_as_csc" if use_prediction_cache
                                              else "bounded_feature_blocks"),
                "claim": "feature recovery on declared evidence; not reference identity accuracy or independent biological replication"}
        finally:
            observed.file.close()
    finally:
        predicted.file.close()
