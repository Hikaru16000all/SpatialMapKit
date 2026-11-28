"""Exact assignment on explicit candidate support; no invented edges."""
from dataclasses import dataclass
from typing import Sequence

import numpy as np
from scipy.optimize import linear_sum_assignment

from .errors import ContractError, InfeasibleMapping


CAPACITY_SOURCES = frozenset({
    "user", "image_estimate", "independent_estimate", "benchmark_truth",
    "cytospace_rna_training_panel_mcn5",
    "same_section_registered_mxif_cell_count",
    "same_section_CODEX_registered_cell_count",
})


def validate_capacity_source(source):
    if source == "benchmark_truth":
        raise ContractError("benchmark truth capacities are forbidden in production run inputs")
    if not isinstance(source, str) or source not in CAPACITY_SOURCES:
        raise ContractError("unsupported capacity source; use a documented capacity provenance value")


def checked_ids(values: Sequence[str], name: str) -> tuple[str, ...]:
    result = tuple(values)
    if not result or any(not isinstance(x, str) or not x.strip() for x in result):
        raise ContractError(f"{name} must contain nonempty string IDs")
    if len(set(result)) != len(result):
        raise ContractError(f"{name} contains duplicate IDs")
    return result


@dataclass(frozen=True)
class MappingResult:
    spatial_ids: tuple[str, ...]
    reference_ids: tuple[str, ...]
    scores: tuple[float, ...]
    task: str
    provenance: dict
    reference_instance_ids: tuple[str, ...] | None = None

    def __post_init__(self):
        if not self.spatial_ids or not (len(self.spatial_ids) == len(self.reference_ids) == len(self.scores)):
            raise ContractError("assignment axes must be nonempty and aligned")
        if self.reference_instance_ids is None:
            checked_ids(self.reference_ids, "selected references")
        else:
            if self.task != "spot_capacity":
                raise ContractError("reference instances are only valid for spot-capacity mapping")
            checked_ids(self.reference_instance_ids, "selected reference instances")
            if len(self.reference_instance_ids) != len(self.reference_ids):
                raise ContractError("selected reference instances must align with source reference IDs")
        if not np.isfinite(self.scores).all():
            raise ContractError("selected scores must be finite")
        if self.task == "cell_unique":
            checked_ids(self.spatial_ids, "spatial cells")
        elif self.task != "spot_capacity":
            raise ContractError("unknown mapping task")

    def as_dict(self):
        return {"task": self.task, "assignments": [
            {"spatial_id": s, "reference_id": r, "score": v,
             **({"reference_instance_id": instance}
                if self.reference_instance_ids is not None else {})}
            for index, (s, r, v) in enumerate(zip(self.spatial_ids, self.reference_ids, self.scores))
            for instance in ([self.reference_instance_ids[index]]
                             if self.reference_instance_ids is not None else [None])
        ], "provenance": self.provenance}


def assign_cells(scores, support, spatial_ids, reference_ids, *, provenance=None):
    """Maximum total score, covering every spatial cell exactly once."""
    spatial = checked_ids(spatial_ids, "spatial cells")
    reference = checked_ids(reference_ids, "reference pool")
    values = np.asarray(scores, dtype=np.float64)
    edges = np.asarray(support)
    if values.shape != (len(spatial), len(reference)) or edges.shape != values.shape:
        raise ContractError("scores/support axes do not match spatial × reference IDs")
    if edges.dtype != np.bool_:
        raise ContractError("support must be an explicit boolean array")
    if len(spatial) > len(reference):
        raise InfeasibleMapping("fewer reference cells than spatial cells")
    if not np.isfinite(values[edges]).all():
        raise ContractError("supported scores must be finite")
    if not edges.any(axis=1).all():
        raise InfeasibleMapping("a spatial cell has no supported reference")
    if edges.all():
        # Complete support already defines every score as feasible. Reuse the
        # score matrix instead of allocating another dense objective matrix.
        objective = values
    else:
        objective = np.full(values.shape, -np.inf)
        objective[edges] = values[edges]
    try:
        rows, columns = linear_sum_assignment(objective, maximize=True)
    except ValueError as exc:
        raise InfeasibleMapping("candidate graph has no complete unique matching") from exc
    if len(rows) != len(spatial) or not edges[rows, columns].all():
        raise InfeasibleMapping("candidate graph has no complete unique matching")
    order = np.argsort(rows)
    columns = columns[order]
    metadata = dict(provenance or {})
    metadata.update(decoder="scipy_exact_rectangular_assignment", adapted_unique_decoder=True,
                    reference_pool_size=len(reference), supported_edges=int(edges.sum()),
                    objective_score_sum=float(values[np.arange(len(spatial)), columns].sum()),
                    tie_policy="fixed input axes; solver deterministic; no perturbation")
    return MappingResult(spatial, tuple(reference[i] for i in columns),
                         tuple(float(values[i, j]) for i, j in enumerate(columns)),
                         "cell_unique", metadata)


def assign_spots(scores, support, spatial_ids, reference_ids, capacities, *, capacity_source, provenance=None):
    """Fill declared spot slots with distinct references; leftovers allowed."""
    spots = checked_ids(spatial_ids, "spots")
    refs = checked_ids(reference_ids, "reference pool")
    sizes = np.asarray(capacities)
    if sizes.shape != (len(spots),) or sizes.dtype.kind not in "iu" or (sizes < 0).any():
        raise ContractError("capacities must be nonnegative integers, one per spot")
    validate_capacity_source(capacity_source)
    total = sum(int(x) for x in sizes)
    if total == 0:
        raise ContractError("at least one nonzero capacity required")
    if total > len(refs):
        raise InfeasibleMapping("spot capacity exceeds available distinct references")
    values, edges = np.asarray(scores), np.asarray(support)
    if values.shape != (len(spots), len(refs)) or edges.shape != values.shape:
        raise ContractError("spot score axes do not match IDs")
    slot_spots = np.repeat(np.arange(len(spots)), sizes.astype(np.int64))
    result = assign_cells(values[slot_spots], edges[slot_spots],
                          [f"slot:{i}" for i in range(total)], refs, provenance=provenance)
    metadata = dict(result.provenance, capacity_source=capacity_source,
                    capacities={s: int(n) for s, n in zip(spots, sizes)},
                    benchmark_only=capacity_source == "benchmark_truth")
    return MappingResult(tuple(spots[i] for i in slot_spots), result.reference_ids,
                         result.scores, "spot_capacity", metadata)
