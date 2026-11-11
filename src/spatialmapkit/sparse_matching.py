"""Exact matching over supplied sparse edges; no top-k pruning is performed."""
import numpy as np
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import min_weight_full_bipartite_matching

from .errors import ContractError, InfeasibleMapping
from .matching import MappingResult, checked_ids


def assign_sparse_cells(row_indices, column_indices, scores, spatial_ids, reference_ids, *, provenance=None):
    spatial = checked_ids(spatial_ids, "spatial cells")
    reference = checked_ids(reference_ids, "reference pool")
    rows, columns, values = np.asarray(row_indices), np.asarray(column_indices), np.asarray(scores, dtype=float)
    if rows.ndim != 1 or columns.shape != rows.shape or values.shape != rows.shape:
        raise ContractError("sparse edge arrays must be aligned vectors")
    if rows.dtype.kind not in "iu" or columns.dtype.kind not in "iu":
        raise ContractError("edge indices must be integers")
    if (rows < 0).any() or (rows >= len(spatial)).any() or (columns < 0).any() or (columns >= len(reference)).any():
        raise ContractError("edge index outside frozen axes")
    if not np.isfinite(values).all():
        raise ContractError("sparse candidate scores must be finite")
    if len(spatial) > len(reference) or len(np.unique(rows)) != len(spatial):
        raise InfeasibleMapping("not enough references or a required row has no candidate")
    keys = rows.astype(np.int64) * len(reference) + columns
    if len(np.unique(keys)) != len(keys):
        raise ContractError("duplicate sparse candidate edges must not be silently summed")
    weights = values.copy()
    offset = 0.0
    if (weights == 0).any():
        # SciPy interprets zero sparse entries as missing edges. A uniform offset
        # preserves the mathematical objective because every solution has n rows.
        magnitude = float(np.max(np.abs(weights), initial=0))
        offset = float(np.nextafter(magnitude, np.inf)) if magnitude else 1.0
        weights += offset
        if (not np.isfinite(weights).all() or (weights == 0).any()
                or len(np.unique(weights)) != len(np.unique(values))):
            raise ContractError("zero-edge encoding loses score distinctions; use dense exact decoder")
    graph = csr_matrix((weights, (rows, columns)), shape=(len(spatial), len(reference)))
    try:
        selected_rows, selected_columns = min_weight_full_bipartite_matching(graph, maximize=True)
    except ValueError as exc:
        raise InfeasibleMapping("sparse candidate graph has no complete unique matching") from exc
    if len(selected_rows) != len(spatial):
        raise InfeasibleMapping("sparse candidate graph lacks full coverage")
    lookup = {int(k): float(v) for k, v in zip(keys, values)}
    order = np.argsort(selected_rows)
    selected_columns = selected_columns[order]
    original = tuple(lookup[i * len(reference) + int(j)] for i, j in enumerate(selected_columns))
    metadata = dict(provenance or {}, decoder="scipy_exact_sparse_bipartite_assignment",
                    adapted_unique_decoder=True, supported_edges=len(values), reference_pool_size=len(reference),
                    sparse_weight_offset=offset, candidate_pruning_applied=False,
                    objective_score_sum=float(sum(original)), tie_policy="fixed axes; no score perturbation")
    return MappingResult(spatial, tuple(reference[j] for j in selected_columns), original, "cell_unique", metadata)
