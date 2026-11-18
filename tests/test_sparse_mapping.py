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


def test_sparse_spot_capacity_matches_exhaustive_with_unsorted_edges_and_zero_scores():
    rng = np.random.default_rng(17)
    spots, refs, capacities = ["s0", "s1"], ["r0", "r1", "r2", "r3"], [1, 2]
    for _ in range(30):
        values = rng.integers(-2, 3, size=(2, 4)).astype(float)
        support = rng.random((2, 4)) > 0.25
        rows, columns = np.nonzero(support)
        order = rng.permutation(len(rows))
        rows, columns = rows[order], columns[order]
        slot_spots = np.repeat(np.arange(2), capacities)
        possibilities = [assignment for assignment in itertools.permutations(range(4), 3)
                         if all(support[spot, ref] for spot, ref in zip(slot_spots, assignment))]
        args = (rows, columns, values[rows, columns], spots, refs, capacities)
        if not possibilities:
            with pytest.raises(InfeasibleMapping):
                assign_sparse_spots(*args, capacity_source="user")
        else:
            result = assign_sparse_spots(*args, capacity_source="user")
            optimum = max(sum(values[spot, ref] for spot, ref in zip(slot_spots, assignment))
                          for assignment in possibilities)
            assert sum(result.scores) == pytest.approx(optimum)
            assert len(set(result.reference_ids)) == 3


def test_sparse_spot_capacity_accepts_registered_mxif_provenance():
    result = assign_sparse_spots([0], [0], [1], ["s"], ["r"], [1],
                                 capacity_source="same_section_registered_mxif_cell_count")
    assert result.provenance["capacity_source"] == "same_section_registered_mxif_cell_count"


def test_sparse_spot_capacity_rejects_impossible_or_invalid_inputs():
    with pytest.raises(InfeasibleMapping, match="exceeds"):
        assign_sparse_spots([0], [0], [1], ["s"], ["r"], [2], capacity_source="user")
    with pytest.raises(InfeasibleMapping, match="no supported"):
        assign_sparse_spots([], [], [], ["s"], ["r1", "r2"], [1], capacity_source="user")
    with pytest.raises(ContractError, match="duplicate"):
        assign_sparse_spots([0, 0], [0, 0], [1, 2], ["s"], ["r1", "r2"], [1],
                            capacity_source="user")
    with pytest.raises(ContractError, match="nonnegative integers"):
        assign_sparse_spots([0], [0], [1], ["s"], ["r"], [-1], capacity_source="user")
