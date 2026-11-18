"""Evaluate transferred protein patterns on a frozen spatial grid, separately from mapping."""
import json
from pathlib import Path

import anndata as ad
import numpy as np
from scipy import sparse
from scipy.stats import spearmanr

from .errors import ContractError
from .matching import checked_ids
from .resources import Budget, preflight
from .workflow import code_identity, write_json


def load_pattern_evaluation_config(path):
    path = Path(path).resolve()
    try:
        config = json.loads(path.read_text(encoding="utf-8"))
    except Exception as exc:
        raise ContractError(f"invalid spatial protein pattern evaluation config: {exc}") from exc
    required = {"schema_version", "predicted", "observed", "query_manifest", "output", "budget"}
    optional = {"null_replicates", "null_seed"}
    if (not isinstance(config, dict) or not required.issubset(config)
            or set(config) - required - optional or config.get("schema_version") != 1):
        raise ContractError("spatial protein pattern evaluation config requires schema 1, predicted/observed H5ADs, frozen query manifest, output and budget; optional null_replicates/null_seed must be paired")
    if ("null_replicates" in config) != ("null_seed" in config):
        raise ContractError("null_replicates and null_seed must be declared together")
    if "null_replicates" in config:
        replicates, seed = config["null_replicates"], config["null_seed"]
        if (not isinstance(replicates, int) or isinstance(replicates, bool)
                or not 1 <= replicates <= 10000
                or not isinstance(seed, int) or isinstance(seed, bool) or seed < 0):
            raise ContractError("null_replicates must be 1..10000 and null_seed must be a nonnegative integer")
    for key in ("predicted", "observed", "query_manifest", "output"):
        if not isinstance(config[key], str) or not config[key].strip():
            raise ContractError(f"{key} must be a nonempty path")
        config[key] = str((path.parent / config[key]).resolve())
    if not isinstance(config["budget"], dict):
        raise ContractError("budget must be an object")
    Budget(**config["budget"])
    return config


def _manifest(path):
    try:
        data = json.loads(Path(path).read_text(encoding="utf-8"))
    except Exception as exc:
        raise ContractError(f"invalid frozen spatial query manifest: {exc}") from exc
    ids = data.get("query_ids") if isinstance(data, dict) else None
    coverage = data.get("spatial_coverage") if isinstance(data, dict) else None
    if (not isinstance(data, dict) or data.get("schema_version") != 1
            or data.get("status") != "frozen_coordinate_only_split"
            or data.get("task") != "cell_unique" or not isinstance(ids, list)
            or data.get("query_sample_size") != len(ids) or not isinstance(coverage, dict)):
        raise ContractError("evaluation requires a frozen coordinate-only cell_unique manifest with spatial grid edges")
    query_ids = checked_ids(ids, "frozen query IDs")
    x_edges, y_edges = coverage.get("x_edges"), coverage.get("y_edges")
    minimum = coverage.get("minimum_selected_cells_per_evaluable_bin")
    if (not isinstance(x_edges, list) or not isinstance(y_edges, list)
            or len(x_edges) != 11 or len(y_edges) != 11
            or not isinstance(minimum, int) or isinstance(minimum, bool) or minimum <= 0):
        raise ContractError("frozen spatial grid must declare 11 x/y edges and a positive bin support floor")
    x_edges, y_edges = np.asarray(x_edges, dtype=float), np.asarray(y_edges, dtype=float)
    if (not np.isfinite(x_edges).all() or not np.isfinite(y_edges).all()
            or np.any(np.diff(x_edges) <= 0) or np.any(np.diff(y_edges) <= 0)):
        raise ContractError("frozen spatial grid edges must be finite and strictly increasing")
    return query_ids, x_edges, y_edges, minimum, coverage


def _json_safe(value):
    """Convert HDF5/NumPy-backed provenance scalars to standard JSON values."""
    if isinstance(value, dict):
        return {str(key): _json_safe(item) for key, item in value.items()}
    if isinstance(value, (list, tuple)):
        return [_json_safe(item) for item in value]
    if isinstance(value, np.ndarray):
        return _json_safe(value.tolist())
    if isinstance(value, np.generic):
        return _json_safe(value.item())
    return value


def _inspect_inputs(config):
    predicted_path, observed_path, manifest_path = (Path(config[key]) for key in
        ("predicted", "observed", "query_manifest"))
    output = Path(config["output"])
    if (not predicted_path.is_file() or not observed_path.is_file() or not manifest_path.is_file()
            or output.exists() or not output.parent.is_dir()):
        raise ContractError("predicted/observed H5ADs and frozen manifest must exist; output must be new under an existing parent")
    query_ids, x_edges, y_edges, minimum, coverage = _manifest(manifest_path)
    predicted = ad.read_h5ad(predicted_path, backed="r")
    observed = ad.read_h5ad(observed_path, backed="r")
    try:
        transfer = predicted.uns.get("spatialmapkit_transfer", {})
        pred_ids = checked_ids(predicted.obs["spatial_id"].astype(str).tolist()
                               if "spatial_id" in predicted.obs else predicted.obs_names.astype(str).tolist(),
                               "prediction spatial IDs")
        reference_ids = checked_ids(predicted.obs["reference_id"].astype(str).tolist()
                                    if "reference_id" in predicted.obs else [],
                                    "selected reference IDs")
        observed_ids = checked_ids(observed.obs_names.astype(str).tolist(), "observed spatial IDs")
        features = checked_ids(predicted.var_names.astype(str).tolist(), "predicted protein features")
        observed_features = checked_ids(observed.var_names.astype(str).tolist(), "observed protein features")
        if (transfer.get("modality") != "protein"
                or transfer.get("value_semantics") != "selected_original_measurements"
                or bool(transfer.get("generated_values", True))):
            raise ContractError("protein evaluation requires disclosed transfer of original measured reference rows")
        if (pred_ids != query_ids or len(reference_ids) != len(query_ids)
                or set(observed_ids) != set(query_ids)
                or len(features) < 2 or set(features) != set(observed_features)):
            raise ContractError("prediction/reference assignments, observed query IDs or protein feature axes do not match the frozen evaluation contract")
        if "spatial" not in observed.obsm or observed.obsm["spatial"].shape != (len(query_ids), 2):
            raise ContractError("observed evaluator H5AD must contain paired two-dimensional spatial coordinates")
        null_replicates = config.get("null_replicates", 0)
        estimate = (len(query_ids) * len(features) * 8 * 8 +
                    (null_replicates + 1) * 100 * len(features) * 8 +
                    (len(x_edges) + len(y_edges)) * 8 + 256 * 1024**2)
        resources = preflight(estimate, Budget(**config["budget"]), output.parent)
        return {"operation": "spatial_protein_pattern_evaluation", "status": "passed",
            "query_cells": len(query_ids), "protein_features": len(features),
            "null_replicates": null_replicates,
            "minimum_selected_cells_per_bin": minimum, "grid_bins": 100,
            "evaluator_truth_read": False, "estimated_working_bytes": estimate, **resources}
    finally:
        predicted.file.close()
        observed.file.close()


def inspect_pattern_evaluation(config):
    return _inspect_inputs(config)


def evaluate_spatial_protein_pattern(config):
    inspection = _inspect_inputs(config)
    query_ids, x_edges, y_edges, minimum, coverage = _manifest(config["query_manifest"])
    predicted = ad.read_h5ad(config["predicted"], backed="r")
    observed = ad.read_h5ad(config["observed"], backed="r")
    try:
        assignment_provenance = _json_safe(dict(predicted.uns.get("spatialmapkit_assignment", {})))
        pred_ids = predicted.obs["spatial_id"].astype(str).tolist()
        observed_lookup = {str(value): index for index, value in enumerate(observed.obs_names)}
        prediction_lookup = {value: index for index, value in enumerate(pred_ids)}
        pred_rows = [prediction_lookup[value] for value in query_ids]
        truth_rows = [observed_lookup[value] for value in query_ids]
        predicted_features = predicted.var_names.astype(str).tolist()
        observed_features = observed.var_names.astype(str).tolist()
        truth_feature_lookup = {value: index for index, value in enumerate(observed_features)}
        truth_columns = [truth_feature_lookup[value] for value in predicted_features]
        predicted_matrix = predicted.X[pred_rows, :]
        predicted_values = np.asarray(predicted_matrix.toarray() if sparse.issparse(predicted_matrix)
                                      else predicted_matrix, dtype=np.float64)
        # Coordinates are mapping metadata. Read them to freeze the grid before
        # opening the evaluator-only protein values.
        coordinates = np.asarray(observed.obsm["spatial"])[truth_rows]
    finally:
        predicted.file.close()
        observed.file.close()
    if not np.isfinite(predicted_values).all() or np.any(predicted_values < 0):
        raise ContractError("protein predictions must contain finite nonnegative measured counts")
    if (np.any(coordinates[:, 0] < x_edges[0]) or np.any(coordinates[:, 0] > x_edges[-1])
            or np.any(coordinates[:, 1] < y_edges[0]) or np.any(coordinates[:, 1] > y_edges[-1])):
        raise ContractError("observed selected-cell coordinates fall outside the frozen full-universe grid")
    x_bin = np.searchsorted(x_edges[1:-1], coordinates[:, 0], side="right")
    y_bin = np.searchsorted(y_edges[1:-1], coordinates[:, 1], side="right")
    # The frozen split manifest serializes bins x-major, then y-minor.
    bin_ids = x_bin * 10 + y_bin
    cell_counts = np.bincount(bin_ids, minlength=100)
    expected_counts = np.asarray(coverage.get("selected_cell_counts_by_bin", []), dtype=np.int64)
    if expected_counts.shape != (10, 10) or not np.array_equal(cell_counts.reshape(10, 10), expected_counts):
        raise ContractError("selected query coordinates do not reproduce the frozen manifest's per-bin cell counts")
    evaluable = cell_counts >= minimum
    if int(evaluable.sum()) != coverage.get("supported_bins"):
        raise ContractError("frozen manifest supported-bin count disagrees with its declared per-bin floor")

    # Freeze the predictions and every null assignment before loading measured
    # evaluator protein. Each null permutes the selected references' paired
    # measurements across the fixed query IDs without reuse or new references.
    predicted_clr = np.log1p(predicted_values)
    predicted_clr -= predicted_clr.mean(axis=1, keepdims=True)
    predicted_bin_means = np.zeros((100, len(predicted_features)), dtype=np.float64)
    for bin_id in np.flatnonzero(cell_counts):
        selected = bin_ids == bin_id
        predicted_bin_means[bin_id] = predicted_clr[selected].mean(axis=0)
    null_replicates = config.get("null_replicates", 0)
    prediction_bins = [predicted_bin_means]
    if null_replicates:
        rng = np.random.Generator(np.random.PCG64(config["null_seed"]))
        for _ in range(null_replicates):
            permuted = predicted_clr[rng.permutation(len(query_ids))]
            permuted_bins = np.zeros_like(predicted_bin_means)
            for bin_id in np.flatnonzero(cell_counts):
                selected = bin_ids == bin_id
                permuted_bins[bin_id] = permuted[selected].mean(axis=0)
            prediction_bins.append(permuted_bins)

    # Only now read the evaluator-only protein matrix. The observed grid and
    # all randomized pairings are already fixed and do not depend on protein truth.
    observed = ad.read_h5ad(config["observed"], backed="r")
    try:
        observed_matrix = observed.X[truth_rows, :][:, truth_columns]
        observed_values = np.asarray(observed_matrix.toarray() if sparse.issparse(observed_matrix)
                                     else observed_matrix, dtype=np.float64)
    finally:
        observed.file.close()
    if (not np.isfinite(observed_values).all() or np.any(observed_values < 0)):
        raise ContractError("CLR protein-pattern evaluation requires finite nonnegative measured counts")
    # Log1p gives an explicit finite treatment of observed zeros; center within
    # each cell over the fixed shared target panel before spatial aggregation.
    observed_clr = np.log1p(observed_values)
    observed_clr -= observed_clr.mean(axis=1, keepdims=True)
    observed_bin_means = np.zeros((100, len(predicted_features)), dtype=np.float64)
    for bin_id in np.flatnonzero(cell_counts):
        selected = bin_ids == bin_id
        observed_bin_means[bin_id] = observed_clr[selected].mean(axis=0)

    score_matrix = np.full((len(prediction_bins), len(predicted_features)), np.nan)
    undefined_reasons = [None] * len(predicted_features)
    for column in range(len(predicted_features)):
        if np.ptp(observed_bin_means[evaluable, column]) == 0:
            undefined_reasons[column] = "constant_observed_bin_means"
            continue
        for replicate, prediction in enumerate(prediction_bins):
            if np.ptp(prediction[evaluable, column]) != 0:
                rho = float(spearmanr(prediction[evaluable, column],
                                      observed_bin_means[evaluable, column]).statistic)
                if np.isfinite(rho):
                    score_matrix[replicate, column] = rho
        if not np.isfinite(score_matrix[0, column]):
            undefined_reasons[column] = "constant_predicted_bin_means"
    values = [float(value) for value in score_matrix[0] if np.isfinite(value)]
    common_defined = np.isfinite(score_matrix).all(axis=0) if null_replicates else np.isfinite(score_matrix[0])
    common_columns = np.flatnonzero(common_defined)
    null_summary = None
    if null_replicates:
        if len(common_columns):
            observed_common_score = float(np.median(score_matrix[0, common_columns]))
            null_scores = np.median(score_matrix[1:, common_columns], axis=1)
            null_q95 = float(np.quantile(null_scores, 0.95))
            empirical_p = float((1 + np.count_nonzero(null_scores >= observed_common_score)) /
                                (null_replicates + 1))
            null_summary = {
                "status": "computed", "metric": "median_feature_spearman_on_spatial_bins",
                "replicates": null_replicates, "seed": config["null_seed"],
                "random_generator": "NumPy PCG64",
                "numpy_version": np.__version__,
                "scheme": "uniform permutation of selected reference protein rows across frozen query IDs",
                "assignment_reference_pool_preserved": True,
                "evaluator_truth_read_after_assignments_frozen": True,
                "common_defined_feature_ids": [predicted_features[index] for index in common_columns],
                "common_defined_feature_count": len(common_columns),
                "observed_score_on_common_axis": observed_common_score,
                "null_scores": null_scores.tolist(), "null_q95": null_q95,
                "empirical_upper_tail_p": empirical_p,
            }
        else:
            null_summary = {
                "status": "not_computable", "metric": "median_feature_spearman_on_spatial_bins",
                "replicates": null_replicates, "seed": config["null_seed"],
                "random_generator": "NumPy PCG64",
                "numpy_version": np.__version__,
                "scheme": "uniform permutation of selected reference protein rows across frozen query IDs",
                "assignment_reference_pool_preserved": True,
                "evaluator_truth_read_after_assignments_frozen": True,
                "common_defined_feature_ids": [], "common_defined_feature_count": 0,
                "observed_score_on_common_axis": None, "null_scores": [],
                "null_q95": None, "empirical_upper_tail_p": None,
            }
    rows = []
    for column, feature in enumerate(predicted_features):
        row = {"feature_id": feature,
               "spearman": float(score_matrix[0, column]) if np.isfinite(score_matrix[0, column]) else None,
               "undefined_reason": undefined_reasons[column]}
        if null_replicates:
            if common_defined[column]:
                feature_null = score_matrix[1:, column]
                row["permutation_null_q95"] = float(np.quantile(feature_null, 0.95))
                row["permutation_empirical_upper_tail_p"] = float(
                    (1 + np.count_nonzero(feature_null >= score_matrix[0, column])) /
                    (null_replicates + 1))
                row["permutation_common_defined"] = True
            else:
                row["permutation_null_q95"] = None
                row["permutation_empirical_upper_tail_p"] = None
                row["permutation_common_defined"] = False
        rows.append(row)
    result = {"status": "completed", "operation": "spatial_protein_pattern_evaluation",
        "evidence": "paired_measured_modality", "query_cells": len(query_ids),
        "assignment_provenance": assignment_provenance,
        "spatial_grid": "frozen 10x10 full-universe coordinate deciles",
        "bin_order": "x-decile-major, then y-decile-minor (matching the frozen manifest)",
        "evaluable_bins": int(evaluable.sum()), "total_bins": 100,
        "minimum_selected_cells_per_bin": minimum,
        "transform": f"per-cell CLR of log1p counts across the fixed {len(predicted_features)}-feature panel, then mean within bin",
        "features": rows, "defined_feature_count": len(values),
        "undefined_feature_count": len(rows) - len(values),
        "median_spearman": float(np.median(values)) if values else None,
        "q1_spearman": float(np.quantile(values, 0.25)) if values else None,
        "q3_spearman": float(np.quantile(values, 0.75)) if values else None,
        "permutation_null": null_summary,
        "bin_cell_counts": cell_counts.reshape(10, 10).tolist(),
        "evaluator_truth_read": True, "code_version": code_identity(),
        "claim": "spatial target-protein pattern transfer on this frozen one-source subquery; not per-cell identity accuracy or method recommendation"}
    output = Path(config["output"])
    output.mkdir()
    write_json(output / "evaluation.json", result)
    write_json(output / "result.json", result)
    write_json(output / "preflight.json", inspection)
    write_json(output / "run_config.json", dict(config, code_version=result["code_version"]))
    return result
