"""Evaluator-only metrics with explicit coverage and claim boundaries."""
import numpy as np
from scipy.stats import rankdata

from .errors import ContractError


def identity_metrics(result, truth):
    """Truth is a spatial-ID → observed-reference-ID dictionary."""
    if result.task != "cell_unique":
        raise ContractError("identity accuracy requires cell-level truth")
    unknown = set(truth) - set(result.spatial_ids)
    if unknown:
        raise ContractError("truth contains unknown spatial IDs")
    pairs = [(s, r) for s, r in zip(result.spatial_ids, result.reference_ids) if s in truth]
    return {"metric": "reference_identity_accuracy", "evidence": "direct_identity_truth",
            "valid": len(pairs), "total": len(result.spatial_ids),
            "value": sum(truth[s] == r for s, r in pairs) / len(pairs) if pairs else None,
            "claim": "identity agreement on annotated query units only; spatial provenance requires dataset evidence"}


def label_transfer_metrics(result, truth):
    """Compare mapped reference labels with evaluator-only spatial labels."""
    if not isinstance(truth, dict) or truth.get("label_kind") not in {"anatomical_region", "cell_type"}:
        raise ContractError("label truth requires label_kind anatomical_region or cell_type")
    provenance = truth.get("label_provenance")
    if "label_provenance" not in truth:
        provenance = {"independence": "unknown", "description": "not declared"}
    elif (not isinstance(provenance, dict) or set(provenance) != {"independence", "description"}
          or not isinstance(provenance["independence"], str)
          or provenance["independence"] not in {"independent", "reference_dependent", "unknown"}
          or not isinstance(provenance["description"], str) or not provenance["description"].strip()):
        raise ContractError("label_provenance requires independence and a nonempty description")
    reference_labels = truth.get("reference_labels")
    if result.task == "spot_capacity":
        if set(truth) - {"label_provenance"} != {"label_kind", "spatial_label_proportions", "reference_labels"}:
            raise ContractError("spot label truth requires label_kind, spatial_label_proportions and reference_labels")
        proportions = truth["spatial_label_proportions"]
        if not isinstance(proportions, dict) or not proportions:
            raise ContractError("spatial_label_proportions must map nonempty spot IDs to label proportions")
        for spot_id, values in proportions.items():
            if not isinstance(spot_id, str) or not spot_id.strip() or not isinstance(values, dict) or not values:
                raise ContractError("each spot must map to nonempty categorical proportions")
            if any(not isinstance(label, str) or not label.strip() for label in values):
                raise ContractError("spot label categories must be nonempty strings")
            if any(not isinstance(value, (int, float)) or isinstance(value, bool)
                   or not np.isfinite(value) or value < 0 for value in values.values()):
                raise ContractError("spot label proportions must be finite nonnegative numbers")
            if not np.isclose(sum(values.values()), 1.0, atol=1e-6):
                raise ContractError("spot label proportions must sum to one")
        if not isinstance(reference_labels, dict) or not reference_labels or any(
                not isinstance(key, str) or not key.strip() or not isinstance(value, str) or not value.strip()
                for key, value in reference_labels.items()):
            raise ContractError("reference_labels must map stable IDs to nonempty categorical strings")
        predicted_by_spot = {}
        for spot_id, reference_id in zip(result.spatial_ids, result.reference_ids):
            if reference_id in reference_labels:
                predicted_by_spot.setdefault(spot_id, []).append(reference_labels[reference_id])
        shared_spots = [spot_id for spot_id in proportions if spot_id in predicted_by_spot]
        unknown = set(proportions) - set(result.spatial_ids)
        if unknown:
            raise ContractError("spatial label truth contains spots outside the mapping query")
        from collections import Counter

        distances = []
        covered_cells = 0
        for spot_id in shared_spots:
            predicted = predicted_by_spot[spot_id]
            covered_cells += len(predicted)
            categories = sorted(set(proportions[spot_id]) | set(predicted))
            p = np.asarray([proportions[spot_id].get(label, 0.0) for label in categories], dtype=float)
            counts = Counter(predicted)
            q = np.asarray([counts[label] / len(predicted) for label in categories], dtype=float)
            midpoint = (p + q) / 2
            positive_p, positive_q = p > 0, q > 0
            kl_p = np.sum(p[positive_p] * np.log2(p[positive_p] / midpoint[positive_p]))
            kl_q = np.sum(q[positive_q] * np.log2(q[positive_q] / midpoint[positive_q]))
            distances.append(float((kl_p + kl_q) / 2))
        return {"metric": "mean_jensen_shannon_divergence", "label_kind": truth["label_kind"],
            "label_provenance": provenance,
            "evidence": "evaluator_only_spot_label_proportions", "value": float(np.mean(distances)) if distances else None,
            "valid": len(distances), "total_spots": len(set(result.spatial_ids)),
            "truth_spots": len(proportions), "mapped_truth_spots": len(shared_spots),
            "covered_mapped_cells": covered_cells,
            "reference_label_coverage": covered_cells / len(result.reference_ids),
            "undefined_reason": None if distances else "no mapped spots overlap annotated label proportions",
            "claim": "spot-level categorical composition agreement; auxiliary evidence, not cell identity accuracy"}
    if result.task != "cell_unique":
        raise ContractError("unsupported mapping task for categorical label evaluation")
    if set(truth) - {"label_provenance"} != {"label_kind", "spatial_labels", "reference_labels"}:
        raise ContractError("cell label truth requires label_kind, spatial_labels and reference_labels")
    spatial_labels = truth["spatial_labels"]
    for name, labels in (("spatial_labels", spatial_labels), ("reference_labels", reference_labels)):
        if (not isinstance(labels, dict) or not labels
                or any(not isinstance(key, str) or not key.strip() for key in labels)
                or any(not isinstance(value, str) or not value.strip() for value in labels.values())):
            raise ContractError(f"{name} must map nonempty stable IDs to nonempty categorical strings")
    predicted_by_spatial = dict(zip(result.spatial_ids, result.reference_ids))
    unknown = set(spatial_labels) - set(predicted_by_spatial)
    if unknown:
        raise ContractError("spatial label truth contains IDs outside the mapping query")
    pairs = [(spatial_labels[spatial_id], reference_labels[reference_id])
             for spatial_id, reference_id in predicted_by_spatial.items()
             if spatial_id in spatial_labels and reference_id in reference_labels]
    observed, predicted = zip(*pairs) if pairs else ((), ())
    reason = None
    value = None
    if len(pairs) < 2:
        reason = "fewer than two labeled mapped cells"
    elif len(set(observed)) < 2 or len(set(predicted)) < 2:
        reason = "one or both label partitions contain fewer than two categories"
    else:
        from collections import Counter

        def choose_two(count):
            return count * (count - 1) / 2

        joint = Counter(zip(observed, predicted))
        observed_counts = Counter(observed)
        predicted_counts = Counter(predicted)
        index = sum(choose_two(count) for count in joint.values())
        observed_index = sum(choose_two(count) for count in observed_counts.values())
        predicted_index = sum(choose_two(count) for count in predicted_counts.values())
        total_pairs = choose_two(len(pairs))
        expected = observed_index * predicted_index / total_pairs
        maximum = 0.5 * (observed_index + predicted_index)
        denominator = maximum - expected
        if denominator > 0:
            value = (index - expected) / denominator
        else:
            reason = "adjusted Rand denominator is zero"
    labeled_spatial = sum(spatial_id in spatial_labels for spatial_id in predicted_by_spatial)
    available_reference = len(pairs)
    return {"metric": "adjusted_rand_index", "label_kind": truth["label_kind"],
            "label_provenance": provenance,
            "evidence": "evaluator_only_categorical_labels", "value": value,
            "valid": len(pairs), "total_mapping": len(result.spatial_ids),
            "annotated_query": len(spatial_labels), "mapped_annotated_query": labeled_spatial,
            "reference_label_coverage": available_reference / labeled_spatial if labeled_spatial else None,
            "coverage_of_annotated_query": available_reference / len(spatial_labels),
            "observed_categories": len(set(observed)), "predicted_categories": len(set(predicted)),
            "undefined_reason": reason,
            "claim": "categorical label agreement for mapped query cells; auxiliary evidence, not cell identity accuracy"}


def feature_metrics(predicted, observed):
    """Per-feature correlations, retaining undefined and constant features."""
    x, y = np.asarray(predicted, dtype=float), np.asarray(observed, dtype=float)
    if x.ndim != 2 or x.shape != y.shape or not np.isfinite(x).all() or not np.isfinite(y).all():
        raise ContractError("evaluation arrays must be finite, aligned 2-D matrices")
    correlations = [None] * x.shape[1]
    ranks = [None] * x.shape[1]
    if x.shape[0] >= 2 and x.shape[1]:
        centered_x = x - np.mean(x, axis=0)
        centered_y = y - np.mean(y, axis=0)
        norm_x = np.sqrt(np.sum(centered_x * centered_x, axis=0))
        norm_y = np.sqrt(np.sum(centered_y * centered_y, axis=0))
        valid = (norm_x > 0) & (norm_y > 0)
        pearson = np.sum(centered_x * centered_y, axis=0)
        np.divide(pearson, norm_x * norm_y, out=pearson, where=valid)
        ranked_x = rankdata(x, axis=0, method="average")
        ranked_y = rankdata(y, axis=0, method="average")
        centered_rank_x = ranked_x - np.mean(ranked_x, axis=0)
        centered_rank_y = ranked_y - np.mean(ranked_y, axis=0)
        rank_norm_x = np.sqrt(np.sum(centered_rank_x * centered_rank_x, axis=0))
        rank_norm_y = np.sqrt(np.sum(centered_rank_y * centered_rank_y, axis=0))
        rank_valid = (rank_norm_x > 0) & (rank_norm_y > 0)
        spearman = np.sum(centered_rank_x * centered_rank_y, axis=0)
        np.divide(spearman, rank_norm_x * rank_norm_y, out=spearman, where=rank_valid)
        for j in np.flatnonzero(valid):
            correlations[j] = float(pearson[j])
        for j in np.flatnonzero(rank_valid):
            ranks[j] = float(spearman[j])
    valid = [v for v in correlations if v is not None]
    return {"metric": "feature_recovery", "pearson": correlations, "spearman": ranks,
            "valid": len(valid), "total": x.shape[1], "undefined": x.shape[1] - len(valid),
            "mean_pearson": float(np.mean(valid)) if valid else None,
            "mse": float(np.mean((x - y) ** 2)),
            "claim": "measured-feature recovery; not cell identity accuracy"}
