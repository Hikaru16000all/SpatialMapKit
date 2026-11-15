import itertools

import numpy as np
import pytest

from spatialmapkit.errors import ContractError, InfeasibleMapping
from spatialmapkit.sparse_matching import assign_sparse_cells, assign_sparse_spots


def test_sparse_signed_zero_scores_match_exhaustive_optimum():
    rng = np.random.default_rng(2)
    for _ in range(40):
        values = rng.integers(-3, 4, size=(4, 6)).astype(float)
        support = rng.random((4, 6)) > 0.5
        rows, columns = np.nonzero(support)
        possibilities = [p for p in itertools.permutations(range(6), 4)
                         if all(support[i, j] for i, j in enumerate(p))]
        args = (rows, columns, values[rows, columns], [f"s{i}" for i in range(4)], [f"r{i}" for i in range(6)])
        if not possibilities:
            with pytest.raises(InfeasibleMapping):
                assign_sparse_cells(*args)
        else:
            result = assign_sparse_cells(*args)
            optimum = max(sum(values[i, j] for i, j in enumerate(p)) for p in possibilities)
            assert sum(result.scores) == pytest.approx(optimum)


def test_duplicate_edges_and_hall_deficiency_fail():
    with pytest.raises(ContractError, match="duplicate"):
        assign_sparse_cells([0, 0], [0, 0], [1, 2], ["a"], ["x"])
    with pytest.raises(InfeasibleMapping):
        assign_sparse_cells([0, 1], [0, 0], [1, 2], ["a", "b"], ["x", "y"])


def test_zero_weight_shift_refuses_lost_distinctions():
    with pytest.raises(ContractError, match="distinctions"):
        assign_sparse_cells([0, 0, 0], [0, 1, 2], [0, 1e-200, 1e200], ["a"], ["x", "y", "z"])


def test_sparse_spot_capacity_exactly_fills_slots_without_reusing_references():
    result = assign_sparse_spots(
        [0, 0, 0, 1, 2, 2, 2], [0, 1, 2, 0, 1, 2, 3], [9, 8, 1, 4, 2, 7, 6],
        ["s1", "s0", "s2"], ["r1", "r2", "r3", "r4"], [2, 0, 1],
        capacity_source="image_estimate")

    assert result.task == "spot_capacity"
    assert result.spatial_ids == ("s1", "s1", "s2")
    assert result.reference_ids == ("r1", "r2", "r3")
    assert len(set(result.reference_ids)) == 3
    assert result.provenance["capacities"] == {"s1": 2, "s0": 0, "s2": 1}
    assert result.provenance["supported_edges"] == 7
    assert result.provenance["expanded_assignment_edges"] == 9
    assert result.provenance["candidate_pruning_applied"] is False


def test_complete_spot_graph_uses_exact_dense_capacity_decoder():
    scores = np.array([[9., 8., 1., 0.], [4., 3., 2., 1.], [2., 7., 6., 5.]])
    capacities = [2, 0, 1]
    rows, columns = np.nonzero(np.ones_like(scores, dtype=bool))
    result = assign_sparse_spots(
        rows, columns, scores[rows, columns],
        ["s0", "s1", "s2"], ["r0", "r1", "r2", "r3"],
        capacities, capacity_source="image_estimate")

    slots = [0, 0, 2]
    optimum = max(sum(scores[spot, ref] for spot, ref in zip(slots, refs))
                  for refs in itertools.permutations(range(4), len(slots)))
    assert sum(result.scores) == pytest.approx(optimum)
    assert result.spatial_ids == ("s0", "s0", "s2")
    assert len(set(result.reference_ids)) == sum(capacities)
    assert result.provenance["capacity_decoder"] == "exact_dense_complete_graph"
    assert result.provenance["candidate_pruning_applied"] is False
    assert result.provenance["expanded_assignment_edges"] == 12


def test_sparse_spot_capacity_rejects_impossible_or_invalid_inputs():
    with pytest.raises(InfeasibleMapping, match="exceeds"):
        assign_sparse_spots([0], [0], [1], ["s"], ["r"], [2], capacity_source="user")
    with pytest.raises(InfeasibleMapping, match="no supported"):
        assign_sparse_spots([], [], [], ["s"], ["r1", "r2"], [1], capacity_source="user")
    with pytest.raises(ContractError, match="nonnegative integers"):
        assign_sparse_spots([0], [0], [1], ["s"], ["r"], [-1], capacity_source="user")
