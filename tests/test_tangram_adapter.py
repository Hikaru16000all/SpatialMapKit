from importlib.metadata import PackageNotFoundError, version
import json

import anndata as ad
import numpy as np
import pandas as pd
import pytest

from spatialmapkit.errors import ContractError
from spatialmapkit.matching import assign_cells
from spatialmapkit.tangram_adapter import (_decoder_probability_support, _native_probability_support,
                                           checked_parameters, native_scores)
from spatialmapkit.workflow import execute, load_config


@pytest.fixture(autouse=True)
def provide_pinned_tangram_metadata(monkeypatch):
    import spatialmapkit.workflow as workflow_module

    current_version = workflow_module.version
    monkeypatch.setattr(workflow_module, "version",
        lambda package: "1.0.4" if package == "tangram-sc" else current_version(package))


@pytest.mark.parametrize("parameters", [{"num_epochs": 0}, {"seed": -1}, {"lambda_g1": 9}, {"learning_rate": float("nan")}])
def test_native_parameters_are_bounded(parameters):
    with pytest.raises(ContractError):
        checked_parameters(parameters)


def test_positive_flat_native_row_retains_all_supported_edges():
    values = np.array([[0.5, 0.5], [0.0, 0.7], [0.0, 0.0]])
    support, flat_ids = _native_probability_support(values, ["tied", "ranked", "zero"])
    np.testing.assert_array_equal(support, [[True, True], [False, True], [False, False]])
    assert flat_ids == ["tied"]
    legacy = _decoder_probability_support(values, support, "reject")
    modern = _decoder_probability_support(values, support, "retain")
    assert not legacy[0].any()
    np.testing.assert_array_equal(modern, support)
    result = assign_cells(values[:2], modern[:2], ["tied", "ranked"], ["r1", "r2"])
    assert result.reference_ids == ("r1", "r2")


def test_tied_row_migration_is_explicit_and_legacy_config_is_preserved(tmp_path):
    config = {"schema_version": 1, "task": "cell_unique", "method": "tangram",
              "spatial": "spatial.h5ad", "reference": "reference.h5ad", "output": "result"}
    path = tmp_path / "config.json"
    path.write_text(json.dumps(config))
    assert checked_parameters(load_config(path).get("method_parameters", {}))["flat_tie_policy"] == "reject"
    config["method_parameters"] = {"flat_tie_policy": "retain"}
    path.write_text(json.dumps(config))
    with pytest.raises(ContractError, match="schema_version 2"):
        load_config(path)
    config["schema_version"] = 2
    path.write_text(json.dumps(config))
    assert load_config(path)["method_parameters"]["flat_tie_policy"] == "retain"
    config["method_parameters"] = {}
    path.write_text(json.dumps(config))
    with pytest.raises(ContractError, match="requires explicit"):
        load_config(path)


def test_generated_example_includes_legacy_and_explicit_tie_migration(tmp_path):
    from spatialmapkit.examples import create_example

    root = tmp_path / "example"
    create_example(root)
    legacy = load_config(root / "mapping_tangram.json")
    modern = load_config(root / "mapping_tangram_v2.json")
    assert legacy["schema_version"] == 1
    assert modern["schema_version"] == 2
    assert modern["method_parameters"]["flat_tie_policy"] == "retain"


def test_legacy_failure_still_preserves_native_positive_support(tmp_path, monkeypatch):
    import spatialmapkit.tangram_adapter as adapter

    reference = ad.AnnData(np.array([[1., 2.], [3., 4.]]),
                           obs=pd.DataFrame(index=["r1", "r2"]), var=pd.DataFrame(index=["g1", "g2"]))
    spatial = reference[:1].copy()
    spatial.obs_names = ["s1"]
    reference.write_h5ad(tmp_path / "reference.h5ad")
    spatial.write_h5ad(tmp_path / "spatial.h5ad")
    path = tmp_path / "config.json"
    path.write_text(json.dumps({"schema_version": 1, "task": "cell_unique", "method": "tangram",
                                "spatial": "spatial.h5ad", "reference": "reference.h5ad", "output": "result"}))
    def fake_native(spatial, reference, genes, parameters):
        retain = parameters.get("flat_tie_policy") == "retain"
        return (np.array([[0.5, 0.5]]), np.array([[retain, retain]]),
                {"flat_positive_score_spatial_ids": ["s1"]})

    monkeypatch.setattr(adapter, "native_scores", fake_native)
    with pytest.raises(ContractError, match="no supported reference"):
        execute(load_config(path))
    with np.load(tmp_path / "result/native_scores.npz") as saved:
        np.testing.assert_array_equal(saved["native_support"], [[True, True]])
        np.testing.assert_array_equal(saved["support"], [[False, False]])
    config = json.loads(path.read_text())
    config.update(schema_version=2, output="result_v2", method_parameters={"flat_tie_policy": "retain"})
    path.write_text(json.dumps(config))
    assert execute(load_config(path))["assignments"] == 1
    with np.load(tmp_path / "result_v2/native_scores.npz") as saved:
        np.testing.assert_array_equal(saved["native_support"], [[True, True]])
        np.testing.assert_array_equal(saved["support"], [[True, True]])


def test_actual_pinned_native_training_and_unique_decode(tmp_path):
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
    assert type(result.provenance["torch_version"]) is str
    assert "经改编" in result.provenance["adaptation"]
    artifact = ad.AnnData(np.zeros((1, 1)))
    artifact.uns["spatialmapkit_assignment"] = result.provenance
    artifact_path = tmp_path / "assignment.h5ad"
    artifact.write_h5ad(artifact_path)
    restored = ad.read_h5ad(artifact_path)
    assert restored.uns["spatialmapkit_assignment"]["torch_version"] == result.provenance["torch_version"]
    np.testing.assert_array_equal(reference.X, before)
