"""Exact matching over supplied sparse edges; no top-k pruning is performed."""
import numpy as np
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import min_weight_full_bipartite_matching

from .errors import ContractError, InfeasibleMapping
from .matching import MappingResult, assign_cells, checked_ids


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
    if capacity_source not in {"user", "image_estimate", "independent_estimate", "benchmark_truth",
                               "cytospace_rna_training_panel_mcn5",
                               "same_section_CODEX_registered_cell_count"}:
        raise ContractError("explicit capacity source required")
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
    keys = rows.astype(np.int64) * len(references) + columns
    if len(np.unique(keys)) != len(keys):
        raise ContractError("duplicate sparse candidate edges must not be silently summed")

    total = int(sum(int(value) for value in sizes))
    if len(values) == len(spots) * len(references):
        # Unique in-range edges covering the full Cartesian product form a
        # complete graph. Decode that case with the dense exact solver rather
        # than expanding every edge and invoking the slower sparse solver.
        dense_scores = np.empty((len(spots), len(references)), dtype=np.float64)
        dense_scores[rows, columns] = values
        slot_spots = np.repeat(np.arange(len(spots), dtype=np.int64), sizes.astype(np.int64))
        slot_ids = ["__spatialmapkit_slot_" + str(index) for index in range(total)]
        result = assign_cells(
            dense_scores[slot_spots],
            np.ones((total, len(references)), dtype=bool),
            slot_ids,
            references,
            provenance=provenance,
        )
        metadata = dict(result.provenance)
        metadata.update(capacity_source=capacity_source,
                        capacities={spot: int(size) for spot, size in zip(spots, sizes)},
                        supported_edges=len(values),
                        expanded_assignment_edges=total * len(references),
                        candidate_pruning_applied=False, adapted_capacity_decoder=True,
                        capacity_decoder="exact_dense_complete_graph")
        return MappingResult(tuple(spots[index] for index in slot_spots), result.reference_ids,
                             result.scores, "spot_capacity", metadata)

    repeats = sizes[rows].astype(np.int64, copy=False)
    expanded_edge_count = int(repeats.sum())
    if expanded_edge_count == 0:
        raise InfeasibleMapping("positive-capacity spots have no supported reference")
    edge_indices = np.repeat(np.arange(len(rows), dtype=np.int64), repeats)
    edge_starts = np.repeat(np.cumsum(repeats, dtype=np.int64) - repeats, repeats)
    slot_offsets = np.arange(expanded_edge_count, dtype=np.int64) - edge_starts
    slot_starts = np.concatenate((np.zeros(1, dtype=np.int64),
                                  np.cumsum(sizes[:-1], dtype=np.int64)))
    expanded_rows = slot_starts[rows[edge_indices]] + slot_offsets
    expanded_columns = columns[edge_indices]
    expanded_scores = values[edge_indices]
    slot_spots = np.repeat(np.arange(len(spots), dtype=np.int64), sizes.astype(np.int64))
    slot_ids = [f"__spatialmapkit_slot_{index}" for index in range(total)]
    result = assign_sparse_cells(expanded_rows, expanded_columns, expanded_scores,
                                 slot_ids, references, provenance=provenance)

    metadata = dict(result.provenance)
    metadata.update(capacity_source=capacity_source,
                    capacities={spot: int(size) for spot, size in zip(spots, sizes)},
                    supported_edges=len(values), expanded_assignment_edges=expanded_edge_count,
                    candidate_pruning_applied=False, adapted_capacity_decoder=True)
    return MappingResult(tuple(spots[index] for index in slot_spots), result.reference_ids,
                         result.scores, "spot_capacity", metadata)
