"""Evaluate uniform-injection and conditional assignment null distributions."""
import json
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
from scipy import sparse

from .errors import ContractError
from .evaluation import feature_metrics
from .matching import checked_ids
from .modality_evaluation import (
    _read_h5ad_feature_block,
    _sparse_detection_metrics,
    evaluate_modality,
)
from .resources import Budget, preflight
from .workflow import code_identity, write_json


_PRIMARY_METRIC = {"rna": "pearson", "protein": "spearman", "atac": "auroc"}


def load_random_null_config(path):
    path = Path(path).resolve()
    try:
        config = json.loads(path.read_text(encoding="utf-8"))
    except Exception as exc:
        raise ContractError(f"invalid random null evaluation config: {exc}") from exc
    required = {"schema_version", "mapping", "prediction", "query_manifest", "reference_modality",
                "observed", "modality", "evidence", "seed", "replicates", "block_features",
                "memory_mib", "output", "budget"}
    optional = {"bootstrap_replicates", "bootstrap_seed"}
    if (not isinstance(config, dict) or set(config) - required - optional
            or required - set(config) or config.get("schema_version") != 1):
        raise ContractError("random null config requires schema 1, frozen assignment and prediction, query manifest, paired reference, evaluator truth, modality, evidence, seed, replicates, block size, memory limit, output and budget")
    for key in ("mapping", "prediction", "query_manifest", "reference_modality", "observed", "output"):
        if not isinstance(config[key], str) or not config[key].strip():
            raise ContractError(f"{key} must be a nonempty path")
        config[key] = str((path.parent / config[key]).resolve())
    if config["modality"] not in _PRIMARY_METRIC:
        raise ContractError("modality must be rna, protein or atac")
    if config["evidence"] not in {"paired_measured_modality", "heldout_features"}:
        raise ContractError("evidence must be paired_measured_modality or heldout_features")
    if config["evidence"] == "heldout_features" and config["modality"] != "rna":
        raise ContractError("heldout_features evidence is currently defined for RNA only")
    if not isinstance(config.get("seed"), int) or isinstance(config.get("seed"), bool):
        raise ContractError("seed must be a nonnegative integer")
    config.setdefault("bootstrap_replicates", 0)
    config.setdefault("bootstrap_seed", config["seed"] + 1)
    for name in ("seed", "replicates", "block_features", "memory_mib",
                 "bootstrap_replicates", "bootstrap_seed"):
        value = config[name]
        if not isinstance(value, int) or isinstance(value, bool):
            raise ContractError(f"{name} must be an integer")
    if (config["seed"] < 0 or config["bootstrap_seed"] < 0
            or config["replicates"] < 1 or config["block_features"] < 1 or config["memory_mib"] < 1
            or config["bootstrap_replicates"] < 0):
        raise ContractError("seeds must be nonnegative; replicates, block_features and memory_mib must be positive; bootstrap_replicates may be zero to disable the interval")
    if config["bootstrap_replicates"] and config["modality"] != "rna":
        raise ContractError("query-row bootstrap intervals are currently defined for the RNA Pearson primary metric")
    if not isinstance(config["budget"], dict):
        raise ContractError("budget must be an object")
    budget = Budget(**config["budget"])
    if config["memory_mib"] > budget.memory_gib * 1024:
        raise ContractError("memory_mib cannot exceed the total declared memory budget")
    return config


def _read_json(path, label):
    try:
        data = json.loads(Path(path).read_text(encoding="utf-8"))
    except Exception as exc:
        raise ContractError(f"invalid {label}: {exc}") from exc
    if not isinstance(data, dict):
        raise ContractError(f"{label} must be a JSON object")
    return data


def _query_contract(path):
    manifest = _read_json(path, "frozen query manifest")
    if manifest.get("schema_version") != 1:
        raise ContractError("query manifest must use schema 1")
    if manifest.get("task") == "cell_unique":
        if (manifest.get("operation") == "slidetags_split_prepare"
                and manifest.get("status") == "completed"):
            ids = checked_ids(manifest.get("query_cell_ids", []), "frozen query IDs")
            references = checked_ids(manifest.get("reference_cell_ids", []), "frozen reference IDs")
            config = manifest.get("config", {})
            if (manifest.get("schema_version") != 1
                    or not isinstance(manifest.get("dataset_id"), str)
                    or not manifest["dataset_id"].strip()
                    or config.get("dataset_id") != manifest["dataset_id"]
                    or config.get("query_cells") != len(ids)
                    or set(ids).intersection(references)
                    or manifest.get("identity_truth") is not False
                    or manifest.get("input_truth_separate_files") is not True):
                raise ContractError("Slide-tags null evaluation requires a completed, disjoint, truth-separated cell split manifest")
            return {"task": "cell_unique", "spatial_ids": ids,
                "reference_ids": references, "capacities": None,
                "capacity_source": None, "manifest": manifest}
        ids = manifest.get("query_ids")
        if (manifest.get("status") != "frozen_coordinate_only_split"
                or not isinstance(ids, list) or manifest.get("query_sample_size") != len(ids)):
            raise ContractError("cell null evaluation requires a frozen coordinate-only cell_unique query manifest")
        return {"task": "cell_unique", "spatial_ids": checked_ids(ids, "frozen query IDs"),
                "reference_ids": None, "capacities": None,
                "capacity_source": None, "manifest": manifest}
    if (manifest.get("operation") == "spot_rna_holdout_prepare" and manifest.get("status") == "completed"
            and manifest.get("task", "spot_capacity") == "spot_capacity"):
        ids = checked_ids(manifest.get("spatial_ids", []), "frozen spot IDs")
        capacities = manifest.get("capacities")
        if (not isinstance(capacities, list) or len(capacities) != len(ids)
                or any(type(value) is not int or value < 0 for value in capacities)
                or sum(capacities) < 1 or sum(capacities) != manifest.get("total_capacity")
                or not isinstance(manifest.get("capacity_source"), str)
                or not manifest["capacity_source"].strip()
                or "truth" in manifest["capacity_source"].casefold()
                or manifest.get("mapping_truth_separated") is not True):
            raise ContractError("spot null evaluation requires a completed frozen manifest with source-backed integer capacities")
        return {"task": "spot_capacity", "spatial_ids": ids, "capacities": tuple(capacities),
                "reference_ids": None, "capacity_source": manifest["capacity_source"], "manifest": manifest}
    raise ContractError("query manifest must describe a frozen cell_unique split or completed spot_rna_holdout_prepare task")


def _assignment_contract(path, query):
    doc = _read_json(path, "completed mapping result")
    task = query["task"]
    assignments = doc.get("assignments")
    if doc.get("task") != task or not isinstance(assignments, list) or not assignments:
        raise ContractError("mapping task must match the frozen query manifest and contain assignments")
    try:
        spatial_ids = tuple(item["spatial_id"] for item in assignments)
        reference_ids = checked_ids([item["reference_id"] for item in assignments], "assigned reference IDs")
        scores = np.asarray([item["score"] for item in assignments], dtype=float)
    except (KeyError, TypeError, ValueError) as exc:
        raise ContractError(f"mapping assignments are malformed: {exc}") from exc
    if len(scores) != len(spatial_ids) or not np.isfinite(scores).all():
        raise ContractError("mapping scores must be finite and align with assignments")
    expected_ids = query["spatial_ids"]
    if task == "cell_unique":
        if checked_ids(spatial_ids, "mapped cell IDs") != expected_ids:
            raise ContractError("mapping cell order differs from the frozen query manifest")
    else:
        if spatial_ids != tuple(np.repeat(expected_ids, query["capacities"]).tolist()):
            raise ContractError("mapping slot order differs from frozen spots and capacities")
    return {"doc": doc, "spatial_ids": spatial_ids, "reference_ids": reference_ids,
            "scores": scores, "task": task}


def _h5ad_axis(path, label):
    try:
        data = ad.read_h5ad(path, backed="r")
    except Exception as exc:
        raise ContractError(f"cannot read {label} H5AD metadata: {exc}") from exc
    try:
        obs_ids = checked_ids(data.obs_names.astype(str).tolist(), f"{label} observation IDs")
        feature_ids = checked_ids(data.var_names.astype(str).tolist(), f"{label} feature IDs")
        return {"obs_ids": obs_ids, "feature_ids": feature_ids,
                "n_obs": data.n_obs, "n_vars": data.n_vars,
                "transfer": dict(data.uns.get("spatialmapkit_transfer", {})),
                "assignment": dict(data.uns.get("spatialmapkit_assignment", {}))}
    finally:
        data.file.close()


def _validate_transfer(config, query, assignment, prediction_axis, reference_axis, observed_axis):
    task = query["task"]
    observed_features = set(observed_axis["feature_ids"])
    if config["evidence"] == "heldout_features":
        if (not observed_features.issubset(prediction_axis["feature_ids"])
                or not observed_features.issubset(reference_axis["feature_ids"])):
            raise ContractError("heldout evaluator feature IDs must be present in the transferred prediction and paired reference")
    else:
        if set(prediction_axis["feature_ids"]) != observed_features:
            raise ContractError("method prediction and evaluator truth must have the same scored feature IDs")
        if set(reference_axis["feature_ids"]) != observed_features:
            raise ContractError("paired reference and evaluator truth must have the same scored feature IDs")
    transfer = prediction_axis["transfer"]
    if transfer.get("task") != task:
        raise ContractError("transferred prediction task differs from the frozen query")
    prediction = ad.read_h5ad(config["prediction"], backed="r")
    try:
        if "spatial_id" not in prediction.obs or "reference_id" not in prediction.obs:
            raise ContractError("transferred prediction must retain spatial_id and reference_id")
        prediction_spatial = tuple(prediction.obs["spatial_id"].astype(str).tolist())
        selected = checked_ids(prediction.obs["reference_id"].astype(str).tolist(),
                               "prediction reference IDs")
        if prediction_spatial != assignment["spatial_ids"]:
            raise ContractError("transferred prediction slot order differs from the frozen mapping")
    finally:
        prediction.file.close()
    if selected != assignment["reference_ids"]:
        raise ContractError("transferred prediction reference IDs differ from the completed mapping")
    if task == "spot_capacity":
        if set(observed_axis["obs_ids"]) != set(query["spatial_ids"]):
            raise ContractError("evaluator spot IDs differ from the frozen capacity axis")
    if task == "cell_unique" and observed_axis["obs_ids"] != query["spatial_ids"]:
        raise ContractError("evaluator cell IDs/order differ from the frozen query manifest")
    if set(reference_axis["obs_ids"]).intersection(query["spatial_ids"]):
        raise ContractError("reference and spatial query IDs must be disjoint")
    if (query.get("reference_ids") is not None
            and reference_axis["obs_ids"] != query["reference_ids"]):
        raise ContractError("paired reference cell axis/order differs from the frozen split manifest")
    reference_lookup = {value: index for index, value in enumerate(reference_axis["obs_ids"])}
    if any(value not in reference_lookup for value in assignment["reference_ids"]):
        raise ContractError("paired reference modality lacks an assigned reference ID")
    if config["evidence"] == "paired_measured_modality":
        if transfer.get("value_semantics") != "selected_original_measurements" or transfer.get("generated_values"):
            raise ContractError("paired measured evaluation requires exact original measured-value transfer provenance")
    return reference_lookup


def inspect_random_null(config):
    paths = [Path(config[key]) for key in
             ("mapping", "prediction", "query_manifest", "reference_modality", "observed")]
    output = Path(config["output"])
    if (any(not path.is_file() for path in paths) or output.exists() or not output.parent.is_dir()):
        raise ContractError("mapping, prediction, frozen manifest and paired/evaluator H5ADs must exist; output must be new under an existing parent")
    query = _query_contract(config["query_manifest"])
    assignment = _assignment_contract(config["mapping"], query)
    axes = {key: _h5ad_axis(config[key], key) for key in
            ("prediction", "reference_modality", "observed")}
    reference_lookup = _validate_transfer(config, query, assignment,
        axes["prediction"], axes["reference_modality"], axes["observed"])
    n_slots = len(assignment["reference_ids"])
    n_query = len(query["spatial_ids"])
    n_features = len(axes["observed"]["feature_ids"])
    union_rows = min(axes["reference_modality"]["n_obs"], 2 * config["replicates"] * n_slots)
    block = min(config["block_features"], n_features)
    # Keep generated slot assignments and their union-relative row indices.
    assignment_bytes = 4 * config["replicates"] * n_slots * 8
    feature_metric_bytes = 2 * config["replicates"] * n_features * 8
    matrix_block_bytes = (union_rows + 2 * n_slots + 2 * n_query) * block * 16
    bootstrap_bytes = 0
    if config["bootstrap_replicates"]:
        bootstrap_bytes = (config["bootstrap_replicates"] * (n_features + n_query) * 8
            + 6 * min(16, config["bootstrap_replicates"]) * n_query * block * 8)
    estimate = assignment_bytes + feature_metric_bytes + matrix_block_bytes + bootstrap_bytes + 256 * 1024**2
    resources = preflight(estimate, Budget(**config["budget"]), output.parent)
    output_estimate = max(16 * 1024**2, n_features * 512 + config["replicates"] * 4096)
    if output_estimate > config["budget"]["max_output_gib"] * 1024**3:
        raise ContractError("random null report estimate exceeds max_output_gib")
    return {"operation": "random_null_evaluation", "status": "passed",
        "task": query["task"], "modality": config["modality"], "evidence": config["evidence"],
        "queries": n_query, "assignment_slots": n_slots,
        "reference_cells": axes["reference_modality"]["n_obs"], "features": n_features,
        "replicates_per_null": config["replicates"], "feature_block": block,
        "bootstrap_replicates": config["bootstrap_replicates"],
        "primary_metric": _PRIMARY_METRIC[config["modality"]],
        "truth_values_read": False, "metadata_only_preflight": True,
        "reference_assignments_present": len(reference_lookup) >= len(assignment["reference_ids"]),
        "estimated_output_bytes": output_estimate, **resources}


def _primary_values(predicted, observed, metric):
    pred_sparse = sparse.csr_matrix(predicted) if sparse.issparse(predicted) else sparse.csr_matrix(np.asarray(predicted))
    obs_sparse = sparse.csr_matrix(observed) if sparse.issparse(observed) else sparse.csr_matrix(np.asarray(observed))
    if not np.isfinite(pred_sparse.data).all() or not np.isfinite(obs_sparse.data).all():
        raise ContractError("null evaluation matrices must contain only finite measured values")
    if (pred_sparse.data < 0).any() or (obs_sparse.data < 0).any():
        raise ContractError("measured modality values must be nonnegative")
    if metric == "auroc":
        return _sparse_detection_metrics(obs_sparse, pred_sparse)[1]
    x = pred_sparse.toarray()
    y = obs_sparse.toarray()
    values = feature_metrics(x, y)
    return values[metric]


def _bootstrap_pearson_block(predicted, observed, indices):
    """Return per-feature Pearson metrics for query-row bootstrap samples."""
    x = sparse.csr_matrix(predicted).toarray() if sparse.issparse(predicted) else np.asarray(predicted, dtype=float)
    y = sparse.csr_matrix(observed).toarray() if sparse.issparse(observed) else np.asarray(observed, dtype=float)
    values = np.full((len(indices), x.shape[1]), np.nan, dtype=np.float64)
    for start in range(0, len(indices), 16):
        stop = min(start + 16, len(indices))
        sample = indices[start:stop]
        xb, yb = x[sample, :], y[sample, :]
        xc = xb - xb.mean(axis=1, keepdims=True)
        yc = yb - yb.mean(axis=1, keepdims=True)
        covariance = np.mean(xc * yc, axis=1)
        denominator = np.sqrt(np.mean(xc * xc, axis=1) * np.mean(yc * yc, axis=1))
        np.divide(covariance, denominator, out=values[start:stop], where=denominator > 0)
    return values


def _make_aggregate(query):
    if query["task"] == "cell_unique":
        return None
    capacities = np.asarray(query["capacities"], dtype=np.int64)
    slot_spots = np.repeat(np.arange(len(capacities), dtype=np.int64), capacities)
    slots = np.arange(len(slot_spots), dtype=np.int64)
    return sparse.csr_matrix((np.ones(len(slots), dtype=np.int8), (slot_spots, slots)),
                             shape=(len(capacities), len(slots)))


def _exact_matrix(left, right):
    difference = sparse.csr_matrix(left) - sparse.csr_matrix(right)
    difference.eliminate_zeros()
    return difference.nnz == 0


def _draw_assignments(config, reference_ids, selected_reference_ids, n_slots):
    children = np.random.SeedSequence(config["seed"]).spawn(2)
    assignments, seeds = [], []
    for model, child in zip(("uniform_injection", "conditional_permutation"), children):
        rng = np.random.default_rng(child)
        model_rows, model_seeds = [], []
        for _ in range(config["replicates"]):
            replicate_seed = int(rng.integers(0, np.iinfo(np.uint64).max, dtype=np.uint64))
            replicate_rng = np.random.default_rng(replicate_seed)
            if model == "uniform_injection":
                rows = replicate_rng.choice(len(reference_ids), size=n_slots, replace=False)
            else:
                rows = replicate_rng.permutation(selected_reference_ids)
            model_rows.append(np.asarray(rows, dtype=np.int64))
            model_seeds.append(replicate_seed)
        assignments.append(np.stack(model_rows))
        seeds.append(model_seeds)
    return assignments, seeds


def evaluate_random_null(config):
    inspection = inspect_random_null(config)
    query = _query_contract(config["query_manifest"])
    assignment = _assignment_contract(config["mapping"], query)
    prediction_axis = _h5ad_axis(config["prediction"], "prediction")
    reference_axis = _h5ad_axis(config["reference_modality"], "reference modality")
    observed_axis = _h5ad_axis(config["observed"], "evaluator truth")
    reference_lookup = _validate_transfer(config, query, assignment,
        prediction_axis, reference_axis, observed_axis)

    reference_ids = reference_axis["obs_ids"]
    selected_rows = np.asarray([reference_lookup[value] for value in assignment["reference_ids"]], dtype=np.int64)
    assignments, replicate_seeds = _draw_assignments(config, reference_ids, selected_rows,
                                                       len(assignment["reference_ids"]))
    union_reference_rows = np.unique(np.concatenate([rows.ravel() for rows in assignments]))
    union_lookup = np.full(len(reference_ids), -1, dtype=np.int64)
    union_lookup[union_reference_rows] = np.arange(len(union_reference_rows), dtype=np.int64)
    union_assignments = [union_lookup[rows] for rows in assignments]

    # Freeze both null assignment ensembles before the first evaluator value is read.
    method_report = evaluate_modality(config["prediction"], config["observed"],
        evidence=config["evidence"], block_features=config["block_features"],
        memory_mib=config["memory_mib"], coverage_policy="exact")
    metric = _PRIMARY_METRIC[config["modality"]]
    method_values = np.asarray([np.nan if value is None else float(value)
                                for value in method_report[metric]], dtype=float)
    features = method_report["feature_ids"]
    if len(features) != len(method_values):
        raise ContractError("method evaluation feature axis does not match its primary metrics")
    observed_rows = {value: index for index, value in enumerate(observed_axis["obs_ids"])}
    reference_features = {value: index for index, value in enumerate(reference_axis["feature_ids"])}
    truth_features = {value: index for index, value in enumerate(observed_axis["feature_ids"])}
    prediction_features = {value: index for index, value in enumerate(prediction_axis["feature_ids"])}
    try:
        reference_columns = np.asarray([reference_features[value] for value in features], dtype=np.int64)
        truth_columns = np.asarray([truth_features[value] for value in features], dtype=np.int64)
        prediction_columns = np.asarray([prediction_features[value] for value in features], dtype=np.int64)
    except KeyError as exc:
        raise ContractError(f"paired reference modality lacks evaluation feature {exc}") from exc
    truth_rows = np.asarray([observed_rows[value] for value in query["spatial_ids"]], dtype=np.int64)
    aggregate = _make_aggregate(query)
    n_features = len(features)
    null_metrics = np.full((2, config["replicates"], n_features), np.nan, dtype=np.float64)
    bootstrap_metrics = None
    bootstrap_indices = None
    if config["bootstrap_replicates"]:
        if metric != "pearson":
            raise ContractError("query-row bootstrap intervals are currently defined for the RNA Pearson primary metric")
        bootstrap_rng = np.random.default_rng(config["bootstrap_seed"])
        bootstrap_indices = bootstrap_rng.integers(0, len(query["spatial_ids"]),
            size=(config["bootstrap_replicates"], len(query["spatial_ids"])), dtype=np.int64)
        bootstrap_metrics = np.full((config["bootstrap_replicates"], n_features),
                                    np.nan, dtype=np.float64)

    output = Path(config["output"])
    output.mkdir()
    try:
        for start in range(0, n_features, config["block_features"]):
            stop = min(start + config["block_features"], n_features)
            truth = _read_h5ad_feature_block(config["observed"], truth_rows,
                                              truth_columns[start:stop])
            reference_values = _read_h5ad_feature_block(config["reference_modality"],
                union_reference_rows, reference_columns[start:stop])
            transferred_values = _read_h5ad_feature_block(config["prediction"],
                np.arange(len(assignment["reference_ids"]), dtype=np.int64), prediction_columns[start:stop])
            selected_reference_values = reference_values[union_lookup[selected_rows], :]
            if not _exact_matrix(transferred_values, selected_reference_values):
                raise ContractError("transferred method values differ from the selected original paired-reference measurements")
            if bootstrap_metrics is not None:
                method_prediction = (aggregate @ transferred_values
                                     if aggregate is not None else transferred_values)
                bootstrap_metrics[:, start:stop] = _bootstrap_pearson_block(
                    method_prediction, truth, bootstrap_indices)
            for model_index in range(2):
                for replicate_index in range(config["replicates"]):
                    selected = reference_values[union_assignments[model_index][replicate_index], :]
                    predicted = aggregate @ selected if aggregate is not None else selected
                    null_metrics[model_index, replicate_index, start:stop] = np.asarray([
                        np.nan if value is None else float(value)
                        for value in _primary_values(predicted, truth, metric)], dtype=float)

        common = np.isfinite(method_values) & np.isfinite(null_metrics).all(axis=(0, 1))
        if not common.any():
            raise ContractError("method and every null replicate have no common defined feature")
        observed_score = float(np.mean(method_values[common]))
        summaries, replicate_rows = {}, []
        for model_index, model in enumerate(("uniform_injection", "conditional_permutation")):
            scores = np.mean(null_metrics[model_index][:, common], axis=1)
            p_value = float((1 + np.count_nonzero(scores >= observed_score)) /
                            (1 + config["replicates"]))
            summaries[model] = {"scores": scores.astype(float).tolist(),
                "mean": float(np.mean(scores)), "median": float(np.median(scores)),
                "method_minus_null_mean": float(observed_score - np.mean(scores)),
                "q95": float(np.percentile(scores, 95)),
                "central_95_percentile_interval": [float(np.percentile(scores, 2.5)),
                    float(np.percentile(scores, 97.5))],
                "empirical_upper_tail_p": p_value,
                "observed_exceeds_q95": bool(observed_score > np.percentile(scores, 95)),
                "assignment_law": ("uniform injection from the full eligible reference pool without replacement"
                    if model == "uniform_injection" else
                    "uniform permutation of the method-selected reference IDs across all query/capacity slots")}
            for replicate_index, score in enumerate(scores):
                replicate_rows.append({"null_model": model, "replicate": replicate_index + 1,
                    "replicate_seed": replicate_seeds[model_index][replicate_index],
                    "primary_metric": metric, "score": float(score)})

        bootstrap = None
        if bootstrap_metrics is not None:
            selected_bootstrap = bootstrap_metrics[:, common]
            defined_per_replicate = np.isfinite(selected_bootstrap).sum(axis=1)
            sums = np.nansum(selected_bootstrap, axis=1)
            bootstrap_scores = np.divide(sums, defined_per_replicate,
                out=np.full(len(defined_per_replicate), np.nan, dtype=np.float64),
                where=defined_per_replicate > 0)
            valid_bootstrap = bootstrap_scores[np.isfinite(bootstrap_scores)]
            if not len(valid_bootstrap):
                raise ContractError("query-row bootstrap produced no defined Pearson metric")
            bootstrap = {"unit": "spatial query rows resampled with replacement",
                "seed": config["bootstrap_seed"], "replicates": config["bootstrap_replicates"],
                "metric": metric, "feature_axis": "method and all null replicates common-defined features",
                "mean": float(np.mean(valid_bootstrap)),
                "percentile_95_interval": [float(np.percentile(valid_bootstrap, 2.5)),
                    float(np.percentile(valid_bootstrap, 97.5))],
                "defined_feature_count_interval": [int(np.percentile(defined_per_replicate, 2.5)),
                    int(np.percentile(defined_per_replicate, 97.5))],
                "valid_replicates": int(len(valid_bootstrap)),
                "claim": "within-source query-sampling uncertainty conditional on the frozen split; not independent-source generalization"}

        uniform_defined = np.isfinite(null_metrics[0]).sum(axis=0)
        conditional_defined = np.isfinite(null_metrics[1]).sum(axis=0)
        uniform_sum = np.nansum(null_metrics[0], axis=0)
        conditional_sum = np.nansum(null_metrics[1], axis=0)
        uniform_mean = np.divide(uniform_sum, uniform_defined,
            out=np.full(n_features, np.nan), where=uniform_defined > 0)
        conditional_mean = np.divide(conditional_sum, conditional_defined,
            out=np.full(n_features, np.nan), where=conditional_defined > 0)
        feature_table = pd.DataFrame({"feature_id": features,
            "method_metric": [None if not np.isfinite(value) else float(value) for value in method_values],
            "uniform_defined_replicates": uniform_defined,
            "conditional_defined_replicates": conditional_defined,
            "uniform_mean": uniform_mean,
            "conditional_mean": conditional_mean,
            "common_defined": common})
        feature_table.to_csv(output / "feature_metrics.tsv", sep="\t", index=False)
        pd.DataFrame(replicate_rows).to_csv(output / "null_distribution.tsv", sep="\t", index=False)
        report = {"status": "completed", "operation": "random_null_evaluation",
            "task": query["task"], "modality": config["modality"], "evidence": config["evidence"],
            "mapping": str(Path(config["mapping"]).resolve()),
            "prediction": str(Path(config["prediction"]).resolve()),
            "observed": str(Path(config["observed"]).resolve()),
            "reference_modality": str(Path(config["reference_modality"]).resolve()),
            "primary_metric": metric, "method_score_common_features": observed_score,
            "method_score_all_defined_features": float(np.nanmean(method_values)),
            "method_score_bootstrap": bootstrap,
            "common_defined_features": int(common.sum()), "total_features": n_features,
            "common_feature_coverage": float(common.sum() / n_features),
            "common_feature_ids": [features[index] for index in np.flatnonzero(common)],
            "replicates_per_null": config["replicates"], "seed": config["seed"],
            "assignment_generation_truth_read": False,
            "formal_99_replicate_distribution": config["replicates"] == 99,
            "rng": "numpy SeedSequence with independent PCG64 streams per null model; per-replicate seeds saved",
            "method_evaluation": {"valid": method_report["valid"],
                "undefined": method_report["undefined"], "mean": method_report.get(f"mean_{metric}")},
            "transfer_values_exact": True,
            "null_distributions": summaries, "truth_read": "evaluator_only",
            "outputs": {"null_distribution": str(output / "null_distribution.tsv"),
                "feature_metrics": str(output / "feature_metrics.tsv")},
            "code_version": code_identity(),
            "claim": "case-specific measured-modality recovery compared with two assignment nulls; not identity accuracy or cross-source generalization"}
        write_json(output / "report.json", report)
        write_json(output / "preflight.json", inspection)
        write_json(output / "run_config.json", dict(config, code_version=report["code_version"]))
        write_json(output / "result.json", {"status": "completed",
            "operation": "random_null_evaluation", "task": query["task"],
            "modality": config["modality"], "primary_metric": metric,
            "method_score_common_features": observed_score,
            "common_defined_features": int(common.sum()), "total_features": n_features,
            "replicates_per_null": config["replicates"], "seed": config["seed"],
            "report": str(output / "report.json")})
        return report
    except Exception as exc:
        write_json(output / "failure.json", {"status": "failed", "operation": "random_null_evaluation",
            "error_type": type(exc).__name__, "message": str(exc)})
        raise
