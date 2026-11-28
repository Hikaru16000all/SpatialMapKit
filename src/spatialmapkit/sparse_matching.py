"""Exact matching over supplied sparse edges; no top-k pruning is performed."""
import numpy as np
from scipy.optimize import linear_sum_assignment
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import min_weight_full_bipartite_matching

from .errors import ContractError, InfeasibleMapping
from .matching import MappingResult, checked_ids, validate_capacity_source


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


def assign_sparse_spots(row_indices, column_indices, scores, spatial_ids, reference_ids, capacities, *,
                        capacity_source, provenance=None):
    """Fill source-declared spot capacities over explicit sparse score edges."""
    spots = checked_ids(spatial_ids, "spots")
    references = checked_ids(reference_ids, "reference pool")
    sizes = np.asarray(capacities)
    if sizes.shape != (len(spots),) or sizes.dtype.kind not in "iu" or (sizes < 0).any():
        raise ContractError("capacities must be nonnegative integers, one per spot")
    validate_capacity_source(capacity_source)
    total = sum(int(value) for value in sizes)
    if total == 0:
        raise ContractError("at least one nonzero capacity required")
    if total > len(references):
        raise InfeasibleMapping("spot capacity exceeds available distinct references")

    rows = np.asarray(row_indices)
    columns = np.asarray(column_indices)
    values = np.asarray(scores, dtype=float)
    if rows.size == 0 and columns.size == 0:
        rows = rows.astype(np.int64)
        columns = columns.astype(np.int64)
    if rows.ndim != 1 or columns.shape != rows.shape or values.shape != rows.shape:
        raise ContractError("sparse edge arrays must be aligned vectors")
    if rows.dtype.kind not in "iu" or columns.dtype.kind not in "iu":
        raise ContractError("edge indices must be integers")
    if ((rows < 0).any() or (rows >= len(spots)).any()
            or (columns < 0).any() or (columns >= len(references)).any()):
        raise ContractError("edge index outside frozen axes")
    if not np.isfinite(values).all():
        raise ContractError("sparse candidate scores must be finite")
    if len(spots) * len(references) > np.iinfo(np.int64).max:
        raise ContractError("spot-reference edge keys exceed int64 capacity")
    keys = (rows.astype(np.int64, copy=False) * len(references)
            + columns.astype(np.int64, copy=False))
    edge_order = np.argsort(keys, kind="stable")
    sorted_keys = keys[edge_order]
    duplicate = bool((sorted_keys[1:] == sorted_keys[:-1]).any())
    del sorted_keys, keys
    if duplicate:
        raise ContractError("duplicate sparse candidate edges must not be silently summed")

    edge_counts = np.bincount(rows.astype(np.int64, copy=False), minlength=len(spots))
    unsupported = np.flatnonzero((sizes > 0) & (edge_counts == 0))
    if len(unsupported):
        raise InfeasibleMapping("positive-capacity spots have no supported reference")
    slot_counts = np.repeat(edge_counts, sizes.astype(np.int64, copy=False))
    indptr = np.empty(total + 1, dtype=np.int64)
    indptr[0] = 0
    np.cumsum(slot_counts, out=indptr[1:])
    expanded_edge_count = int(indptr[-1])
    if expanded_edge_count == 0:
        raise InfeasibleMapping("positive-capacity spots have no supported reference")

    weights = values
    offset = 0.0
    if (weights == 0).any():
        weights = values.copy()
        magnitude = float(np.max(np.abs(weights), initial=0))
        offset = float(np.nextafter(magnitude, np.inf)) if magnitude else 1.0
        weights += offset
        if (not np.isfinite(weights).all() or (weights == 0).any()
                or len(np.unique(weights)) != len(np.unique(values))):
            raise ContractError("zero-edge encoding loses score distinctions; use dense exact decoder")

    index_dtype = np.int32 if len(references) <= np.iinfo(np.int32).max else np.int64
    expanded_columns = np.empty(expanded_edge_count, dtype=index_dtype)
    expanded_scores = np.empty(expanded_edge_count, dtype=np.float64)
    edge_starts = np.concatenate((np.zeros(1, dtype=np.int64), np.cumsum(edge_counts, dtype=np.int64)))
    slot_starts = np.concatenate((np.zeros(1, dtype=np.int64), np.cumsum(sizes, dtype=np.int64)))
    for spot_index in range(len(spots)):
        edge_start, edge_stop = int(edge_starts[spot_index]), int(edge_starts[spot_index + 1])
        if edge_start == edge_stop:
            continue
        positions = edge_order[edge_start:edge_stop]
        spot_columns = columns[positions]
        spot_scores = weights[positions]
        for slot in range(int(slot_starts[spot_index]), int(slot_starts[spot_index + 1])):
            start, stop = int(indptr[slot]), int(indptr[slot + 1])
            expanded_columns[start:stop] = spot_columns
            expanded_scores[start:stop] = spot_scores

    graph = csr_matrix((expanded_scores, expanded_columns, indptr),
                       shape=(total, len(references)), copy=False)
    if total <= 256 and len(references) <= 256:
        # SciPy's sparse solver can stall on small repeated-row capacity graphs.
        # This bounded exact dense path preserves support and avoids that failure.
        objective = np.full((total, len(references)), -np.inf, dtype=np.float64)
        for slot in range(total):
            start, stop = int(indptr[slot]), int(indptr[slot + 1])
            objective[slot, expanded_columns[start:stop]] = expanded_scores[start:stop]
        try:
            selected_rows, selected_columns = linear_sum_assignment(objective, maximize=True)
        except ValueError as exc:
            raise InfeasibleMapping("sparse candidate graph has no complete unique matching") from exc
    else:
        try:
            selected_rows, selected_columns = min_weight_full_bipartite_matching(graph, maximize=True)
        except ValueError as exc:
            raise InfeasibleMapping("sparse candidate graph has no complete unique matching") from exc
    if len(selected_rows) != total:
        raise InfeasibleMapping("sparse candidate graph lacks full coverage")
    selected_order = np.argsort(selected_rows)
    selected_columns = selected_columns[selected_order]
    slot_spots = np.repeat(np.arange(len(spots), dtype=np.int64), sizes.astype(np.int64))
    selected_scores = np.empty(total, dtype=np.float64)
    for slot, (spot_index, reference_index) in enumerate(zip(slot_spots, selected_columns)):
        edge_start, edge_stop = int(edge_starts[spot_index]), int(edge_starts[spot_index + 1])
        positions = edge_order[edge_start:edge_stop]
        spot_columns = columns[positions]
        position = int(np.searchsorted(spot_columns, reference_index))
        if position >= len(spot_columns) or spot_columns[position] != reference_index:
            raise ContractError("sparse solver returned an unsupported reference edge")
        selected_scores[slot] = values[positions[position]]

    metadata = dict(provenance or {})
    metadata.update(decoder="scipy_exact_sparse_bipartite_assignment",
                    adapted_unique_decoder=True, supported_edges=len(values),
                    reference_pool_size=len(references), sparse_weight_offset=offset,
                    objective_score_sum=float(selected_scores.sum()),
                    tie_policy="fixed axes; no score perturbation")
    metadata.update(capacity_source=capacity_source,
                    capacities={spot: int(size) for spot, size in zip(spots, sizes)},
                    supported_edges=len(values), expanded_assignment_edges=expanded_edge_count,
                    candidate_pruning_applied=False, adapted_capacity_decoder=True)
    return MappingResult(tuple(spots[index] for index in slot_spots),
                         tuple(references[index] for index in selected_columns),
                         tuple(float(value) for value in selected_scores), "spot_capacity", metadata)
