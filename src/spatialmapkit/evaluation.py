"""Evaluator-only metrics with explicit coverage and claim boundaries."""
import numpy as np
from scipy.stats import pearsonr, spearmanr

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
    correlations = []
    ranks = []
    for j in range(x.shape[1]):
        if x.shape[0] < 2 or np.ptp(x[:, j]) == 0 or np.ptp(y[:, j]) == 0:
            correlations.append(None)
            ranks.append(None)
        else:
            correlations.append(float(pearsonr(x[:, j], y[:, j]).statistic))
            ranks.append(float(spearmanr(x[:, j], y[:, j]).statistic))
    valid = [v for v in correlations if v is not None]
    return {"metric": "feature_recovery", "pearson": correlations, "spearman": ranks,
            "valid": len(valid), "total": x.shape[1], "undefined": x.shape[1] - len(valid),
            "mean_pearson": float(np.mean(valid)) if valid else None,
            "mse": float(np.mean((x - y) ** 2)),
            "claim": "measured-feature recovery; not cell identity accuracy"}
