"""Transparent reference comparators; not claims of benchmark superiority."""
import numpy as np
from scipy import sparse

from .errors import ContractError, InfeasibleMapping


def checked_correlation_parameters(parameters):
    allowed = {"candidate_mode", "candidate_k", "max_candidate_k", "block_rows"}
    if set(parameters) - allowed:
        raise ContractError(f"unknown correlation method parameters: {sorted(set(parameters) - allowed)}")
    mode = parameters.get("candidate_mode", "auto")
    if mode not in {"auto", "exact", "sparse_candidates"}:
        raise ContractError("candidate_mode must be auto, exact or sparse_candidates")
    candidate_k = parameters.get("candidate_k", 64)
    max_candidate_k = parameters.get("max_candidate_k", 512)
    block_rows = parameters.get("block_rows", 128)
    if any(type(value) is not int or value < 1
           for value in (candidate_k, max_candidate_k, block_rows)):
        raise ContractError("candidate_k, max_candidate_k and block_rows must be positive integers")
    if candidate_k > max_candidate_k:
        raise ContractError("candidate_k cannot exceed max_candidate_k")
    return {"candidate_mode": mode, "candidate_k": candidate_k,
            "max_candidate_k": max_candidate_k, "block_rows": block_rows}


def use_sparse_candidates(method, parameters, n_spatial, n_reference):
    if method not in {"pearson", "cosine"}:
        return False
    settings = checked_correlation_parameters(parameters)
    if settings["candidate_mode"] == "exact":
        return False
    if settings["candidate_mode"] == "sparse_candidates":
        return True
    return n_spatial > 512 or n_spatial * n_reference > 10_000_000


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


def correlation_candidate_scores(spatial, reference, *, metric="pearson", candidate_k=512,
                                 block_rows=128, required_spatial=None):
    """Return exact top-k correlation edges using bounded query blocks.

    Candidate pruning is explicit: the returned graph contains only each
    required query row's highest-scoring reference edges. Scores on retained
    edges are exact Pearson/cosine values; global assignment is exact only on
    this candidate graph.
    """
    if metric not in {"pearson", "cosine"}:
        raise ContractError("unknown reference comparator")
    if (type(candidate_k) is not int or candidate_k < 1
            or type(block_rows) is not int or block_rows < 1):
        raise ContractError("candidate_k and block_rows must be positive integers")
    left_sparse, right_sparse = sparse.issparse(spatial), sparse.issparse(reference)
    left = sparse.csr_matrix(spatial, dtype=np.float64, copy=True) if left_sparse else np.asarray(spatial, dtype=np.float64)
    right = sparse.csr_matrix(reference, dtype=np.float64, copy=True) if right_sparse else np.asarray(reference, dtype=np.float64)
    if (left.ndim != 2 or right.ndim != 2 or left.shape[1] != right.shape[1]
            or left.shape[1] < (2 if metric == "pearson" else 1)):
        raise ContractError("feature axes are incompatible for correlation scoring")
    for matrix in (left, right):
        payload = matrix.data if sparse.issparse(matrix) else matrix
        if not np.isfinite(payload).all():
            raise ContractError("method inputs must be finite")
    n_features = left.shape[1]

    def row_statistics(matrix):
        if sparse.issparse(matrix):
            matrix.sum_duplicates()
            matrix.eliminate_zeros()
            sums = np.asarray(matrix.sum(axis=1)).ravel()
            squares = np.asarray(matrix.multiply(matrix).sum(axis=1)).ravel()
        else:
            sums = matrix.sum(axis=1)
            squares = np.einsum("ij,ij->i", matrix, matrix)
        if metric == "pearson":
            norms = np.sqrt(np.maximum(0.0, squares - sums * sums / n_features))
        else:
            norms = np.sqrt(squares)
        return sums, norms

    left_sums, left_norms = row_statistics(left)
    right_sums, right_norms = row_statistics(right)
    valid_left, valid_right = left_norms > 0, right_norms > 0
    required = (np.ones(left.shape[0], dtype=bool) if required_spatial is None
                else np.asarray(required_spatial, dtype=bool))
    if required.shape != (left.shape[0],):
        raise ContractError("required_spatial must align with query rows")
    if np.any(required & ~valid_left):
        raise InfeasibleMapping("required spatial rows have undefined correlation scores")
    available = np.flatnonzero(valid_right)
    if len(available) < 1:
        raise InfeasibleMapping("reference rows have no defined correlation scores")
    k = min(candidate_k, len(available))
    query_rows, candidate_columns, candidate_values = [], [], []

    for start in range(0, left.shape[0], block_rows):
        stop = min(start + block_rows, left.shape[0])
        selected_rows = np.flatnonzero(required[start:stop]) + start
        if not len(selected_rows):
            continue
        block = left[selected_rows]
        if sparse.issparse(block) and sparse.issparse(right):
            products = (block @ right.T).toarray()
        elif sparse.issparse(block):
            products = np.asarray(block @ right.T)
        elif sparse.issparse(right):
            products = np.asarray(right @ block.T).T
        else:
            products = block @ right.T
        if metric == "pearson":
            products -= np.outer(left_sums[selected_rows] / n_features, right_sums)
        products /= left_norms[selected_rows, None]
        np.divide(products, right_norms[None, :], out=products,
                  where=right_norms[None, :] > 0)
        products[:, ~valid_right] = -np.inf
        for local, spatial_row in enumerate(selected_rows):
            if k == len(available):
                columns = available.copy()
            else:
                row_scores = products[local, available]
                provisional = np.argpartition(-row_scores, k - 1)[:k]
                threshold = float(np.min(row_scores[provisional]))
                above = available[row_scores > threshold]
                tied = available[row_scores == threshold]
                columns = np.concatenate((above, tied[:k - len(above)]))
            order = np.lexsort((columns, -products[local, columns]))
            columns = columns[order]
            query_rows.append(int(spatial_row))
            candidate_columns.append(columns.astype(np.int64, copy=False))
            candidate_values.append(products[local, columns].astype(np.float64, copy=True))

    if not query_rows:
        raise InfeasibleMapping("no spatial rows require assignment")
    return (np.asarray(query_rows, dtype=np.int64),
            np.vstack(candidate_columns), np.vstack(candidate_values),
            {"candidate_policy": "exact_top_k_per_query", "candidate_k": int(k),
             "candidate_rows": len(query_rows), "candidate_scoring_block_rows": block_rows,
             "candidate_global_optimum_guaranteed": False})
