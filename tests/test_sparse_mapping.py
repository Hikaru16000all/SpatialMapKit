import itertools

import numpy as np
import pytest

from spatialmapkit.errors import ContractError, InfeasibleMapping
from spatialmapkit.sparse_matching import assign_sparse_cells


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
