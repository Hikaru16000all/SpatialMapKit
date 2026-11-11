"""Transparent reference comparators; not claims of benchmark superiority."""
import numpy as np
from scipy import sparse

from .errors import ContractError


def correlation_scores(spatial, reference, *, metric="pearson"):
    """All-reference Pearson/cosine candidates; undefined pairs are unsupported."""
    left = spatial.toarray() if sparse.issparse(spatial) else np.asarray(spatial)
    right = reference.toarray() if sparse.issparse(reference) else np.asarray(reference)
    left, right = left.astype(np.float64), right.astype(np.float64)
    if left.ndim != 2 or right.ndim != 2 or left.shape[1] != right.shape[1]:
        raise ContractError("feature axes must match")
    if not np.isfinite(left).all() or not np.isfinite(right).all():
        raise ContractError("method inputs must be finite")
    if metric == "pearson":
        left -= left.mean(axis=1, keepdims=True)
        right -= right.mean(axis=1, keepdims=True)
    elif metric != "cosine":
        raise ContractError("unknown reference comparator")
    norm_left, norm_right = np.linalg.norm(left, axis=1), np.linalg.norm(right, axis=1)
    valid_left, valid_right = norm_left > 0, norm_right > 0
    left = np.divide(left, norm_left[:, None], out=np.zeros_like(left), where=valid_left[:, None])
    right = np.divide(right, norm_right[:, None], out=np.zeros_like(right), where=valid_right[:, None])
    scores = left @ right.T
    support = valid_left[:, None] & valid_right[None, :]
    return scores, support
