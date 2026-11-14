from importlib.metadata import PackageNotFoundError, version

import anndata as ad
import numpy as np
import pandas as pd
import pytest

from spatialmapkit.errors import ContractError
from spatialmapkit.matching import assign_cells
from spatialmapkit.tangram_adapter import (
    checked_parameters, native_scores, _decoder_probability_support, _native_probability_support)


@pytest.mark.parametrize("parameters", [{"num_epochs": 0}, {"seed": -1}, {"lambda_g1": 9}, {"learning_rate": float("nan")}])
def test_native_parameters_are_bounded(parameters):
    with pytest.raises(ContractError):
        checked_parameters(parameters)


def test_actual_pinned_native_training_and_unique_decode():
    try:
        installed = version("tangram-sc")
    except PackageNotFoundError:
        pytest.skip("native Tangram environment not installed")
    if installed != "1.0.4":
        pytest.skip("requires pinned native Tangram environment")
    reference = ad.AnnData(np.array([[1, 4, 8, 2], [8, 3, 1, 5], [2, 9, 3, 1]], dtype=np.float32),
        obs=pd.DataFrame(index=["r1", "r2", "r3"]), var=pd.DataFrame(index=["a", "b", "c", "d"]))
    spatial = reference[:2].copy()
    spatial.obs_names = ["s1", "s2"]
    spatial.obs["secret_region"] = ["hidden_a", "hidden_b"]
    before = reference.X.copy()
    scores, support, provenance = native_scores(spatial, reference, reference.var_names.tolist(), {"num_epochs": 3})
    repeated_scores, repeated_support, _ = native_scores(
        spatial, reference, reference.var_names.tolist(), {"num_epochs": 3})
    result = assign_cells(scores, support, spatial.obs_names.tolist(), reference.obs_names.tolist(), provenance=provenance)
    np.testing.assert_array_equal(scores, repeated_scores)
    np.testing.assert_array_equal(support, repeated_support)
    assert len(set(result.reference_ids)) == 2
    assert result.provenance["native_version"] == "1.0.4"
    assert "经改编" in result.provenance["adaptation"]
    np.testing.assert_array_equal(reference.X, before)


def test_flat_positive_rows_require_explicit_policy_and_keep_native_support():
    values = np.array([[0.5, 0.5, 0.5], [0.6, 0.4, 0.0], [0.0, 0.0, 0.0]])
    native_support, flat_ids = _native_probability_support(values, ["flat", "variable", "zero"])
    assert native_support.tolist() == [[True, True, True], [True, True, False], [False, False, False]]
    assert flat_ids == ["flat"]
    rejected = _decoder_probability_support(values, native_support, "reject")
    assert rejected.tolist() == [
        [False, False, False], [True, True, False], [False, False, False]]
    assert _decoder_probability_support(values, native_support, "retain").tolist() == native_support.tolist()
    assert checked_parameters({})["flat_tie_policy"] == "reject"
    assert checked_parameters({"flat_tie_policy": "retain"})["flat_tie_policy"] == "retain"
    with pytest.raises(ContractError, match="flat_tie_policy"):
        checked_parameters({"flat_tie_policy": "arbitrary"})
