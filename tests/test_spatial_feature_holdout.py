import json

import anndata as ad
import numpy as np
import pandas as pd
import pytest
from scipy import sparse

from spatialmapkit.errors import ContractError
from spatialmapkit.modality_evaluation import evaluate_modality
from spatialmapkit.score_io import write_score_graph
from spatialmapkit.spatial_feature_holdout import (
    _shared_feature_split, inspect_feature_holdout, load_feature_holdout_config,
    prepare_feature_holdout,
)
from spatialmapkit.workflow import execute, load_config


def _write(path, values, obs_ids, feature_ids, coordinates=None):
    obj = ad.AnnData(sparse.csr_matrix(values),
        obs=pd.DataFrame({"source_label": ["hidden"] * len(obs_ids)}, index=obs_ids),
        var=pd.DataFrame(index=feature_ids))
    if coordinates is not None:
        obj.obsm["spatial"] = np.asarray(coordinates)
    obj.write_h5ad(path)


def _budget():
    return {"memory_gib": 2, "disk_gib": 0.1, "threads": 1,
            "timeout_seconds": 60, "max_output_gib": 1}


def test_spatial_feature_holdout_is_deterministic_disjoint_and_exact(tmp_path):
    _write(tmp_path / "spatial.h5ad",
        [[1, 2, 3, 4, 5], [5, 4, 3, 2, 1], [2, 4, 6, 8, 10]],
        ["s1", "s2", "s3"], ["g1", "g2", "g3", "g4", "g5"],
        [[0, 0], [1, 0], [2, 0]])
    _write(tmp_path / "reference.h5ad",
        [[30, 20, 40, 10, 50], [3, 2, 4, 1, 5]],
        ["r1", "r2"], ["g3", "g2", "g4", "g1", "g5"])
    config_path = tmp_path / "config.json"
    config_path.write_text(json.dumps({"schema_version": 1,
        "spatial_source": "spatial.h5ad", "reference_source": "reference.h5ad",
        "dataset_id": "test", "feature_seed": 20261115, "holdout_fraction": 0.4,
        "output": "prepared", "budget": _budget()}))
    config = load_feature_holdout_config(config_path)
    expected = _shared_feature_split(["g1", "g2", "g3", "g4", "g5"],
        ["g3", "g2", "g4", "g1", "g5"], 0.4, 20261115)
    assert expected == _shared_feature_split(["g5", "g4", "g3", "g2", "g1"],
        ["g1", "g2", "g3", "g4", "g5"], 0.4, 20261115)
    assert inspect_feature_holdout(config)["status"] == "passed"
    result = prepare_feature_holdout(config)
    assert result["value_and_axis_audit_passed"] is True
    training = ad.read_h5ad(tmp_path / "prepared/mapping_inputs/spatial_training.h5ad")
    reference = ad.read_h5ad(tmp_path / "prepared/mapping_inputs/reference_training.h5ad")
    evaluator = ad.read_h5ad(tmp_path / "prepared/evaluator_only/spatial_heldout_features.h5ad")
    training_features, held_features = expected[0], expected[1]
    assert training.var_names.tolist() == reference.var_names.tolist() == training_features
    assert evaluator.var_names.tolist() == held_features
    assert set(training_features).isdisjoint(held_features)
    assert set(training_features) | set(held_features) == set(expected[2])
    assert training.obs_names.tolist() == evaluator.obs_names.tolist() == ["s1", "s2", "s3"]
    assert "source_label" not in training.obs and "source_label" not in evaluator.obs
    assert training.obsm["spatial"].tolist() == evaluator.obsm["spatial"].tolist()
    training.file.close()
    reference.file.close()
    evaluator.file.close()
    manifest = json.loads((tmp_path / "prepared/manifest.json").read_text())
    assert manifest["mapping_inputs_exclude_heldout_values"] is True
    assert manifest["evaluator_values_materialized"] is True
    assert manifest["value_and_axis_audit_passed"] is True


def test_spot_mapping_provenance_reaches_heldout_feature_evaluation(tmp_path):
    _write(tmp_path / "spatial.h5ad",
        [[1, 2, 3, 4, 5], [5, 4, 3, 2, 1], [2, 4, 6, 8, 10]],
        ["s1", "s2", "s3"], ["g1", "g2", "g3", "g4", "g5"],
        [[0, 0], [1, 0], [2, 0]])
    _write(tmp_path / "reference.h5ad",
        [[30, 20, 40, 10, 50], [3, 2, 4, 1, 5]],
        ["r1", "r2"], ["g3", "g2", "g4", "g1", "g5"])
    prep_path = tmp_path / "prepare.json"
    prep_path.write_text(json.dumps({"schema_version": 1,
        "spatial_source": "spatial.h5ad", "reference_source": "reference.h5ad",
        "dataset_id": "test", "feature_seed": 31, "holdout_fraction": 0.4,
        "output": "prepared", "budget": _budget()}))
    prepare_feature_holdout(load_feature_holdout_config(prep_path))
    manifest = json.loads((tmp_path / "prepared/manifest.json").read_text())
    run_path = tmp_path / "mapping.json"
    run_path.write_text(json.dumps({"schema_version": 1, "task": "spot_capacity",
        "method": "pearson", "spatial": "prepared/mapping_inputs/spatial_training.h5ad",
        "reference": "prepared/mapping_inputs/reference_training.h5ad",
        "paired_modalities": {"rna": "reference.h5ad"},
        "capacities": [1, 1, 0], "capacity_source": "user",
        "output": "mapped", "budget": _budget()}))
    result = execute(load_config(run_path))
    assert result["assignments"] == 2
    prediction_path = tmp_path / "mapped/transferred_rna.h5ad"
    prediction = ad.read_h5ad(prediction_path)
    try:
        assert list(prediction.uns["spatialmapkit_transfer"]["feature_holdout"]["heldout_feature_ids"]) == manifest["heldout_feature_ids"]
        assert list(prediction.uns["spatialmapkit_assignment"]["shared_features"]) == manifest["training_feature_ids"]
    finally:
        prediction.file.close()
    report = evaluate_modality(prediction_path,
        tmp_path / "prepared/evaluator_only/spatial_heldout_features.h5ad",
        evidence="heldout_features", block_features=2)
    assert report["task"] == "spot_capacity"
    assert report["feature_ids"] == manifest["heldout_feature_ids"]
    assert report["scored_spatial_units"] == 3


def test_external_score_graph_uses_and_records_only_frozen_training_features(tmp_path):
    _write(tmp_path / "spatial.h5ad",
        [[1, 2, 3, 4, 5], [5, 4, 3, 2, 1], [2, 4, 6, 8, 10]],
        ["s1", "s2", "s3"], ["g1", "g2", "g3", "g4", "g5"])
    _write(tmp_path / "reference.h5ad",
        [[30, 20, 40, 10, 50], [3, 2, 4, 1, 5]],
        ["r1", "r2"], ["g3", "g2", "g4", "g1", "g5"])
    prep_path = tmp_path / "prepare.json"
    prep_path.write_text(json.dumps({"schema_version": 1,
        "spatial_source": "spatial.h5ad", "reference_source": "reference.h5ad",
        "dataset_id": "external_test", "feature_seed": 31, "holdout_fraction": 0.4,
        "output": "prepared", "budget": _budget()}))
    prepare_feature_holdout(load_feature_holdout_config(prep_path))
    manifest = json.loads((tmp_path / "prepared/manifest.json").read_text())
    write_score_graph(tmp_path / "score_graph", row_indices=[0, 1], column_indices=[0, 1],
        scores=[0.9, 0.8], spatial_ids=["s1", "s2", "s3"], reference_ids=["r1", "r2"],
        feature_ids=manifest["training_feature_ids"], method_id="external_test",
        source_version="v1", score_semantics="similarity", adaptation="fixed test scores")
    run_path = tmp_path / "mapping.json"
    run_path.write_text(json.dumps({"schema_version": 1, "task": "spot_capacity",
        "method": "native_score_graph", "score_graph": "score_graph",
        "spatial": "prepared/mapping_inputs/spatial_training.h5ad",
        "reference": "prepared/mapping_inputs/reference_training.h5ad",
        "paired_modalities": {"rna": "reference.h5ad"},
        "capacities": [1, 1, 0], "capacity_source": "user",
        "output": "mapped_external", "budget": _budget()}))
    result = execute(load_config(run_path))
    assert result["status"] == "completed" and result["assignments"] == 2
    mapping = json.loads((tmp_path / "mapped_external/mapping.json").read_text())
    assert mapping["provenance"]["shared_features"] == manifest["training_feature_ids"]
    assert mapping["provenance"]["native_score_manifest"]["feature_ids"] == manifest["training_feature_ids"]
    report = evaluate_modality(tmp_path / "mapped_external/transferred_rna.h5ad",
        tmp_path / "prepared/evaluator_only/spatial_heldout_features.h5ad",
        evidence="heldout_features", block_features=2)
    assert report["feature_ids"] == manifest["heldout_feature_ids"]
    assert report["scored_spatial_units"] == 3


def test_feature_holdout_rejects_too_small_intersection():
    with pytest.raises(ContractError, match="three exact shared feature IDs"):
        _shared_feature_split(["a", "b"], ["a", "b"], 0.2, 1)
