"""Transparent reference comparators; not claims of benchmark superiority."""
import numpy as np
from scipy import sparse

from .errors import ContractError, InfeasibleMapping


def require_candidate_rows(spatial, reference, *, metric, required_spatial=None,
                          required_assignments=None):
    """Reject correlation inputs whose query rows cannot have any candidate."""
    if metric not in {"pearson", "cosine"}:
        raise ContractError("unknown reference comparator")

    def valid_rows(matrix):
        if sparse.issparse(matrix):
            values = sparse.csr_matrix(matrix, dtype=np.float64, copy=True)
            values.sum_duplicates()
            values.eliminate_zeros()
            if metric == "cosine":
                return np.asarray(values.multiply(values).sum(axis=1)).ravel() > 0
            width = values.shape[1]
            totals = np.asarray(values.sum(axis=1)).ravel()
            means = totals / width
            norms = np.empty(values.shape[0], dtype=np.float64)
            for row in range(values.shape[0]):
                row_values = values.data[values.indptr[row]:values.indptr[row + 1]]
                deviations = row_values - means[row]
                squared = np.dot(deviations, deviations)
                squared += (width - row_values.size) * means[row] ** 2
                norms[row] = squared
            return norms > 0
        dense = np.asarray(matrix, dtype=np.float64)
        if metric == "pearson":
            dense = dense - dense.mean(axis=1, keepdims=True)
        return np.linalg.norm(dense, axis=1) > 0

    query_valid = valid_rows(spatial)
    reference_valid = valid_rows(reference)
    required = (np.ones(query_valid.shape, dtype=bool) if required_spatial is None
                else np.asarray(required_spatial, dtype=bool))
    if required.shape != query_valid.shape:
        raise ContractError("required spatial mask must align with spatial rows")
    unsupported = int((~query_valid & required).sum())
    if unsupported:
        noun = "cell" if unsupported == 1 else "cells"
        verb = "has" if unsupported == 1 else "have"
        raise InfeasibleMapping(
            f"{unsupported} spatial {noun} {verb} undefined {metric} scores and no supported reference")
    assignments = (int(required.sum()) if required_assignments is None
                   else required_assignments)
    if (not isinstance(assignments, (int, np.integer)) or isinstance(assignments, bool)
            or assignments < 0):
        raise ContractError("required assignment count must be a nonnegative integer")
    supported_references = int(reference_valid.sum())
    if supported_references < assignments:
        noun = "cell" if supported_references == 1 else "cells"
        verb = "has" if supported_references == 1 else "have"
        raise InfeasibleMapping(
            f"only {supported_references} reference {noun} {verb} defined {metric} scores "
            f"for {assignments} required assignments")


def correlation_scores(spatial, reference, *, metric="pearson"):
    """All-reference Pearson/cosine candidates; undefined pairs are unsupported."""
    if metric == "cosine" and (sparse.issparse(spatial) or sparse.issparse(reference)):
        left = sparse.csr_matrix(spatial, dtype=np.float64, copy=True)
        right = sparse.csr_matrix(reference, dtype=np.float64, copy=True)
        left.sum_duplicates()
        right.sum_duplicates()
        if left.shape[1] != right.shape[1] or not np.isfinite(left.data).all() or not np.isfinite(right.data).all():
            raise ContractError("feature axes must match and method inputs must be finite")
        norms = [np.sqrt(np.asarray(matrix.multiply(matrix).sum(axis=1)).ravel()) for matrix in (left, right)]
        if any(not np.isfinite(norm).all() for norm in norms):
            raise ContractError("cosine norm overflow; no clipping or rectification")
        valid_left, valid_right = norms[0] > 0, norms[1] > 0
        left = sparse.diags(np.divide(1., norms[0], out=np.zeros_like(norms[0]), where=valid_left)) @ left
        right = sparse.diags(np.divide(1., norms[1], out=np.zeros_like(norms[1]), where=valid_right)) @ right
        scores = (left @ right.T).toarray()
        return scores, valid_left[:, None] & valid_right[None, :]
    if metric == "pearson" and sparse.issparse(spatial) and sparse.issparse(reference):
        left = sparse.csr_matrix(spatial, dtype=np.float64, copy=True)
        right = sparse.csr_matrix(reference, dtype=np.float64, copy=True)
        left.sum_duplicates()
        right.sum_duplicates()
        left.eliminate_zeros()
        right.eliminate_zeros()
        if (left.shape[1] != right.shape[1] or left.shape[1] < 2
                or not np.isfinite(left.data).all() or not np.isfinite(right.data).all()):
            raise ContractError("feature axes must match and method inputs must be finite")
        n_features = left.shape[1]
        sum_left = np.asarray(left.sum(axis=1)).ravel()
        sum_right = np.asarray(right.sum(axis=1)).ravel()
        mean_left = sum_left / n_features
        mean_right = sum_right / n_features

        def centered_norms(matrix, means):
            norms = np.empty(matrix.shape[0], dtype=np.float64)
            for row in range(matrix.shape[0]):
                values = matrix.data[matrix.indptr[row]:matrix.indptr[row + 1]]
                deviations = values - means[row]
                norm_squared = np.dot(deviations, deviations)
                norm_squared += (n_features - values.size) * means[row] ** 2
                norms[row] = np.sqrt(norm_squared)
            return norms

        norm_left = centered_norms(left, mean_left)
        norm_right = centered_norms(right, mean_right)
        valid_left, valid_right = norm_left > 0, norm_right > 0
        scores = (left @ right.T).toarray()
        for row in range(left.shape[0]):
            if not valid_left[row]:
                scores[row].fill(0.)
                continue
            scores[row] -= sum_left[row] * mean_right
            scores[row] /= norm_left[row]
            np.divide(scores[row], norm_right, out=scores[row], where=valid_right)
            scores[row, ~valid_right] = 0.
        return scores, valid_left[:, None] & valid_right[None, :]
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
