import gzip
from pathlib import Path

import pandas as pd
import pytest
from scipy import sparse
from scipy.io import mmread

from examples.method_plugin.cellmap_external import (
    estimate_working_bytes,
    _write_matrix_market,
    validate_native_assignments,
)


def test_cellmap_working_estimate_includes_pairwise_and_expanded_matrices():
    estimate = estimate_working_bytes(100, 200, 3, 5, 4)
    expected = 128 * 1024**3 + 10 * 300 + 3 * 5 * 8 + 4 * 5 * 16
    assert estimate == expected


def test_matrix_market_export_preserves_observation_by_feature_orientation(tmp_path: Path):
    matrix = sparse.csr_matrix([[0, 2, 3], [4, 0, 5]], dtype=float)
    path = tmp_path / "matrix.mtx.gz"
    _write_matrix_market(path, matrix)
    with gzip.open(path, "rb") as stream:
        restored = mmread(stream, spmatrix=True).tocsr()
    assert (restored != matrix).nnz == 0


def test_native_assignment_audit_accepts_exact_capacities_and_unique_references():
    assignments = pd.DataFrame({
        "spot_id": ["s1", "s1", "s3"],
        "reference_id": ["c1", "c2", "c3"],
    })
    result = validate_native_assignments(assignments, ["s1", "s2", "s3"],
                                         ["c1", "c2", "c3", "c4"], [2, 0, 1])
    assert result == {"assigned_cells": 3, "unique_reference_cells": 3,
                      "exact_capacity_match": True}


@pytest.mark.parametrize("assignments", [
    pd.DataFrame({"spot_id": ["s1", "s1", "s3"],
                  "reference_id": ["c1", "c1", "c3"]}),
    pd.DataFrame({"spot_id": ["s1", "s3"],
                  "reference_id": ["c1", "c3"]}),
    pd.DataFrame({"spot_id": ["s1", "s1", "s3"],
                  "reference_id": ["c1", "c2", "outside"]}),
])
def test_native_assignment_audit_rejects_duplicate_underfill_and_unknown_reference(assignments):
    with pytest.raises(ValueError):
        validate_native_assignments(assignments, ["s1", "s2", "s3"],
                                    ["c1", "c2", "c3", "c4"], [2, 0, 1])
