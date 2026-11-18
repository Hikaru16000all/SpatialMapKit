import json
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import pytest
from scipy import sparse

from spatialmapkit.errors import ContractError
from spatialmapkit.paired_assignment_transfer import (
    load_assignment_transfer_config, transfer_completed_assignment)
from spatialmapkit.paired_spatial_subquery import (
    _read_manifest, load_subquery_config, inspect_spatial_subquery, prepare_spatial_subquery)
from spatialmapkit.random_unique_control import (
    _query_ids, load_random_control_config, prepare_random_control)
from spatialmapkit.spatial_protein_pattern_evaluation import (
    load_pattern_evaluation_config, evaluate_spatial_protein_pattern)


def _write(path, values, obs_ids, feature_ids, coordinates=None, obs=None, uns=None):
    data = ad.AnnData(sparse.csr_matrix(values),
        obs=pd.DataFrame(index=obs_ids) if obs is None else obs,
        var=pd.DataFrame(index=feature_ids))
    if coordinates is not None:
        data.obsm["spatial"] = np.asarray(coordinates)
    if uns:
        data.uns.update(uns)
    data.write_h5ad(path)


def _budget():
    return {"memory_gib": 2, "disk_gib": .01, "threads": 1,
            "timeout_seconds": 60, "max_output_gib": 1}


def _manifest(path, ids, *, coverage=None):
    value = {"schema_version": 1, "status": "frozen_coordinate_only_split",
             "task": "cell_unique", "query_ids": ids, "query_sample_size": len(ids)}
    if coverage is not None:
        value["spatial_coverage"] = coverage
    path.write_text(json.dumps(value))


def test_spatial_subquery_preserves_frozen_order_and_separates_protein(tmp_path):
    _write(tmp_path / "rna.h5ad", [[20, 2], [10, 1], [99, 9]],
        ["q2", "q1", "extra"], ["g1", "g2"],
        [[2, 0], [1, 0], [3, 0]])
    _write(tmp_path / "protein.h5ad", [[8, 7], [2, 1], [4, 3]],
        ["extra", "q1", "q2"], ["p1", "p2"],
        [[3, 0], [1, 0], [2, 0]])
    _manifest(tmp_path / "manifest.json", ["q1", "q2"])
    path = tmp_path / "subquery.json"
    path.write_text(json.dumps({"schema_version": 1, "rna_source": "rna.h5ad",
        "protein_source": "protein.h5ad", "query_manifest": "manifest.json",
        "protein_feature_ids": ["p2", "p1"], "output": "subquery", "budget": _budget()}))
    config = load_subquery_config(path)
    result = prepare_spatial_subquery(config)
    assert result["all_saved_values_and_coordinates_exact"] is True
    query = ad.read_h5ad(tmp_path / "subquery/query_rna.h5ad")
    evaluator = ad.read_h5ad(tmp_path / "subquery/evaluator_protein.h5ad")
    assert query.obs_names.tolist() == evaluator.obs_names.tolist() == ["q1", "q2"]
    np.testing.assert_array_equal(query.X.toarray(), [[10, 1], [20, 2]])
    np.testing.assert_array_equal(evaluator.X.toarray(), [[1, 2], [3, 4]])
    assert "protein" not in query.var_names.tolist()
    assert bool(evaluator.uns["spatialmapkit_frozen_query"]["mapping_input_forbidden"])


def test_subquery_rejects_malformed_manifest_and_missing_frozen_id(tmp_path):
    malformed = tmp_path / "malformed.json"
    malformed.write_text("[]")
    with pytest.raises(ContractError, match="JSON object"):
        _read_manifest(malformed)
    with pytest.raises(ContractError, match="JSON object"):
        _query_ids(malformed)
    _write(tmp_path / "rna.h5ad", [[1], [2]], ["q1", "q2"], ["g"], [[0, 0], [1, 0]])
    _write(tmp_path / "protein.h5ad", [[3], [4]], ["q1", "q2"], ["p"], [[0, 0], [1, 0]])
    _manifest(tmp_path / "manifest.json", ["q1", "missing"])
    path = tmp_path / "subquery.json"
    path.write_text(json.dumps({"schema_version": 1, "rna_source": "rna.h5ad",
        "protein_source": "protein.h5ad", "query_manifest": "manifest.json",
        "protein_feature_ids": ["p"], "output": "subquery", "budget": _budget()}))
    with pytest.raises(ContractError, match="absent from spatial inputs"):
        inspect_spatial_subquery(load_subquery_config(path))


def test_assignment_transfer_aligns_reference_rows_and_rejects_wrong_query_order(tmp_path):
    mapping = {"task": "cell_unique", "assignments": [
        {"spatial_id": "q1", "reference_id": "r2", "score": .8},
        {"spatial_id": "q2", "reference_id": "r1", "score": .7}],
        "provenance": {"method": "pearson", "method_id": "pearson"}}
    (tmp_path / "mapping.json").write_text(json.dumps(mapping))
    _manifest(tmp_path / "manifest.json", ["q1", "q2"])
    _write(tmp_path / "protein.h5ad", [[1, 2], [3, 4], [5, 6]],
        ["r1", "r2", "r3"], ["p1", "p2"])
    path = tmp_path / "transfer.json"
    path.write_text(json.dumps({"schema_version": 1, "mapping": "mapping.json",
        "query_manifest": "manifest.json", "paired_modality": "protein.h5ad",
        "modality": "protein", "output": "transfer", "budget": _budget()}))
    result = transfer_completed_assignment(load_assignment_transfer_config(path))
    assert result["all_values_and_axes_exact"] is True
    prediction = ad.read_h5ad(tmp_path / "transfer/transferred_protein.h5ad")
    assert prediction.obs["reference_id"].tolist() == ["r2", "r1"]
    np.testing.assert_array_equal(prediction.X.toarray(), [[3, 4], [1, 2]])
    _manifest(tmp_path / "wrong-order.json", ["q2", "q1"])
    config = load_assignment_transfer_config(path)
    config["query_manifest"] = str(tmp_path / "wrong-order.json")
    config["output"] = str(tmp_path / "transfer-wrong")
    with pytest.raises(ContractError, match="differs from the frozen query manifest"):
        from spatialmapkit.paired_assignment_transfer import inspect_assignment_transfer
        inspect_assignment_transfer(config)


def test_assignment_transfer_carries_frozen_feature_split_provenance(tmp_path):
    mapping = {"task": "cell_unique", "assignments": [
        {"spatial_id": "q1", "reference_id": "r1", "score": .8}],
        "provenance": {"method": "tangram", "method_id": "tangram"}}
    (tmp_path / "mapping.json").write_text(json.dumps(mapping))
    split = {"schema_version": 1, "operation": "slidetags_split_prepare", "dataset_id": "slide-tags",
        "task": "cell_unique", "status": "completed", "identity_truth": False,
        "input_truth_separate_files": True, "query_cell_ids": ["q1"],
        "matching_rna_features": ["g1", "g2"], "heldout_rna_features": ["g3"],
        "config": {"source": "/data/paired.h5ad", "feature_seed": 17, "holdout_fraction": .25}}
    (tmp_path / "split.json").write_text(json.dumps(split))
    _write(tmp_path / "rna.h5ad", [[10, 20, 30]], ["r1"], ["g1", "g2", "g3"])
    path = tmp_path / "transfer.json"
    path.write_text(json.dumps({"schema_version": 1, "mapping": "mapping.json",
        "query_manifest": "split.json", "paired_modality": "rna.h5ad", "modality": "rna",
        "output": "transfer", "budget": _budget()}))
    transfer_completed_assignment(load_assignment_transfer_config(path))
    prediction = ad.read_h5ad(tmp_path / "transfer/transferred_rna.h5ad")
    provenance = prediction.uns["spatialmapkit_transfer"]["feature_holdout"]
    assert provenance["dataset_id"] == "slide-tags"
    assert list(provenance["training_feature_ids"]) == ["g1", "g2"]
    assert list(provenance["heldout_feature_ids"]) == ["g3"]
    assert provenance["feature_seed"] == 17
    assert json.loads((tmp_path / "transfer/run_config.json").read_text())["operation"] == "paired_assignment_transfer"


def test_random_control_is_seeded_unique_and_uses_original_values(tmp_path):
    _manifest(tmp_path / "manifest.json", ["q1", "q2"])
    _write(tmp_path / "protein.h5ad", [[1, 2], [3, 4], [5, 6]],
        ["r1", "r2", "r3"], ["p1", "p2"])
    path = tmp_path / "random.json"
    path.write_text(json.dumps({"schema_version": 1, "query_manifest": "manifest.json",
        "reference_protein": "protein.h5ad", "seed": 19, "output": "random-a", "budget": _budget()}))
    first = prepare_random_control(load_random_control_config(path))
    config = load_random_control_config(path)
    config["output"] = str(tmp_path / "random-b")
    second = prepare_random_control(config)
    assert first["unique_references"] == second["unique_references"] == 2
    a = ad.read_h5ad(tmp_path / "random-a/random_protein_prediction.h5ad")
    b = ad.read_h5ad(tmp_path / "random-b/random_protein_prediction.h5ad")
    assert a.obs["reference_id"].tolist() == b.obs["reference_id"].tolist()
    assert len(set(a.obs["reference_id"])) == 2


def test_spatial_protein_evaluation_aligns_observed_ids_features_and_grid(tmp_path):
    ids = ["q1", "q2"]
    _manifest(tmp_path / "manifest.json", ids, coverage={
        "x_edges": list(range(11)), "y_edges": list(range(11)),
        "minimum_selected_cells_per_evaluable_bin": 1,
        "supported_bins": 2,
        "selected_cell_counts_by_bin": [[1] + [0] * 9] + [[0] * 10 for _ in range(8)] + [[0] * 9 + [1]]})
    pred_obs = pd.DataFrame({"spatial_id": ids, "reference_id": ["r1", "r2"]}, index=ids)
    _write(tmp_path / "predicted.h5ad", [[10, 1], [1, 10]], ids, ["p1", "p2"],
        obs=pred_obs, uns={
            "spatialmapkit_transfer": {"modality": "protein",
                "value_semantics": "selected_original_measurements", "generated_values": False},
            "spatialmapkit_assignment": {"method": "pearson"}})
    obs_ids = ["q2", "q1"]
    obs_rows = pd.DataFrame(index=obs_ids)
    _write(tmp_path / "observed.h5ad", [[10, 1], [1, 10]], obs_ids,
        ["p2", "p1"], [[10, 10], [0, 0]], obs=obs_rows)
    path = tmp_path / "evaluation.json"
    path.write_text(json.dumps({"schema_version": 1, "predicted": "predicted.h5ad",
        "observed": "observed.h5ad", "query_manifest": "manifest.json",
        "output": "evaluation", "budget": _budget()}))
    result = evaluate_spatial_protein_pattern(load_pattern_evaluation_config(path))
    assert result["evaluable_bins"] == 2
    assert result["defined_feature_count"] == 2
    assert result["median_spearman"] == pytest.approx(1.0)

    null_config = json.loads(path.read_text())
    null_config.update(null_replicates=9, null_seed=1701, output="evaluation-null")
    null_path = tmp_path / "evaluation-null.json"
    null_path.write_text(json.dumps(null_config))
    null_result = evaluate_spatial_protein_pattern(load_pattern_evaluation_config(null_path))
    null_summary = null_result["permutation_null"]
    assert null_summary["status"] == "computed"
    assert null_summary["replicates"] == 9
    assert null_summary["seed"] == 1701
    assert null_summary["assignment_reference_pool_preserved"] is True
    assert null_summary["evaluator_truth_read_after_assignments_frozen"] is True
    assert len(null_summary["null_scores"]) == 9

    repeat_config = dict(null_config, output="evaluation-null-repeat")
    repeat_path = tmp_path / "evaluation-null-repeat.json"
    repeat_path.write_text(json.dumps(repeat_config))
    repeat_result = evaluate_spatial_protein_pattern(load_pattern_evaluation_config(repeat_path))
    assert repeat_result["permutation_null"]["null_scores"] == null_summary["null_scores"]


def test_spatial_protein_pattern_null_requires_replicates_and_seed_together(tmp_path):
    path = tmp_path / "invalid-null.json"
    path.write_text(json.dumps({"schema_version": 1, "predicted": "predicted.h5ad",
        "observed": "observed.h5ad", "query_manifest": "manifest.json",
        "output": "evaluation", "budget": _budget(), "null_replicates": 99}))
    with pytest.raises(ContractError, match="must be declared together"):
        load_pattern_evaluation_config(path)
