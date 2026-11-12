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
