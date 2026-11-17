import json
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import pytest
from scipy import sparse

from spatialmapkit.errors import ContractError, ResourceLimit
from spatialmapkit.modality_evaluation import evaluate_modality, _detection_metrics
from spatialmapkit.modality_evaluation import _read_h5ad_feature_block, _sparse_detection_metrics


def make_pair(tmp_path):
    measured = ad.AnnData(sparse.csr_matrix([[1., 4., 7.], [0., 4., 1.], [2., 4., 0.]]),
        obs=pd.DataFrame(index=["s1", "s2", "s3"]), var=pd.DataFrame(index=["a", "constant", "b"]))
    predicted = measured[[1, 2, 0], :].copy()
    predicted.obs["spatial_id"] = predicted.obs_names
    predicted.obs_names = ["assignment:0", "assignment:1", "assignment:2"]
    predicted.uns["spatialmapkit_transfer"] = {"generated_values": False, "value_semantics": "selected_original_measurements"}
    predicted.write_h5ad(tmp_path / "predicted.h5ad")
    measured[[2, 0, 1], [2, 0, 1]].write_h5ad(tmp_path / "truth.h5ad")
    return predicted, measured


def test_both_axes_align_by_ids_and_constants_remain_undefined(tmp_path):
    make_pair(tmp_path)
    report = evaluate_modality(tmp_path / "predicted.h5ad", tmp_path / "truth.h5ad",
                               evidence="paired_measured_modality", block_features=1)
    assert report["spatial_ids"] == ["s2", "s3", "s1"]
    assert report["feature_ids"] == ["a", "constant", "b"]
    assert report["pearson"] == [pytest.approx(1), None, pytest.approx(1)]
    assert report["mse"] == 0 and report["valid"] == 2 and report["undefined"] == 1
    assert report["average_precision"] == [pytest.approx(1), None, pytest.approx(1)]
    assert report["auroc"] == [pytest.approx(1), None, pytest.approx(1)]
    assert report["detection_valid"] == 2 and report["detection_undefined"] == 1
    assert report["truth_read_strategy"] == "selected_csr_rows_cached_as_csc"
    assert report["prediction_read_strategy"] == "selected_matrix_cached_as_csc"
    assert report["provenance_verified_against_reference"] is False


def test_heldout_evidence_rejects_full_axis_without_frozen_split(tmp_path):
    make_pair(tmp_path)
    with pytest.raises(ContractError, match="frozen mapping and evaluator split provenance"):
        evaluate_modality(tmp_path / "predicted.h5ad", tmp_path / "truth.h5ad",
                          evidence="heldout_features")


def test_csr_truth_cache_matches_bounded_reads_with_reordered_axes(tmp_path, monkeypatch):
    import spatialmapkit.modality_evaluation as evaluator

    make_pair(tmp_path)
    cached = evaluate_modality(tmp_path / "predicted.h5ad", tmp_path / "truth.h5ad",
                               evidence="paired_measured_modality", block_features=1)
    monkeypatch.setattr(evaluator, "_csr_cache_estimate", lambda path: None)
    monkeypatch.setattr(evaluator, "_csc_cache_estimate", lambda path: None)
    fallback = evaluate_modality(tmp_path / "predicted.h5ad", tmp_path / "truth.h5ad",
                                 evidence="paired_measured_modality", block_features=1)
    assert cached["truth_read_strategy"] == "selected_csr_rows_cached_as_csc"
    assert cached["prediction_read_strategy"] == "selected_matrix_cached_as_csc"
    assert fallback["truth_read_strategy"] == "bounded_feature_blocks"
    assert fallback["prediction_read_strategy"] == "bounded_feature_blocks"
    for key in ("pearson", "spearman", "feature_mse", "average_precision", "auroc"):
        assert cached[key] == fallback[key]


def test_prediction_cache_is_skipped_when_memory_budget_does_not_fit(tmp_path, monkeypatch):
    import spatialmapkit.modality_evaluation as evaluator

    make_pair(tmp_path)
    monkeypatch.setattr(evaluator, "_csc_cache_estimate", lambda path: 100 * 1024**2)
    report = evaluate_modality(tmp_path / "predicted.h5ad", tmp_path / "truth.h5ad",
                               evidence="paired_measured_modality", block_features=1, memory_mib=100)
    assert report["prediction_read_strategy"] == "bounded_feature_blocks"


def test_detection_metrics_handle_ranking_ties_and_undefined_classes():
    observed = np.asarray([[1, 0, 1], [0, 1, 1], [1, 0, 1], [0, 1, 1]], dtype=float)
    predicted = np.asarray([[0.9, 0.5, 1], [0.8, 0.5, 1], [0.2, 0.5, 1], [0.1, 0.5, 1]])
    ap, auroc = _detection_metrics(observed, predicted)
    assert ap[0] == pytest.approx(5 / 6)
    assert auroc[0] == pytest.approx(0.75)
    assert ap[1] == pytest.approx(0.5) and auroc[1] == pytest.approx(0.5)
    assert ap[2] is None and auroc[2] is None


def test_sparse_detection_metrics_match_dense_with_implicit_zeros_and_ties():
    observed = np.asarray([[1., 0., 1.], [0., 1., 1.], [1., 0., 1.], [0., 1., 1.]])
    predicted = np.asarray([[0.9, 0., 1.], [0.8, 0., 1.], [0., 0., 1.], [0., 0., 1.]])
    expected = _detection_metrics(observed, predicted)
    actual = _sparse_detection_metrics(sparse.csr_matrix(observed), sparse.csr_matrix(predicted))
    for actual_values, expected_values in zip(actual, expected):
        assert actual_values == pytest.approx(expected_values, nan_ok=True)


@pytest.mark.parametrize("seed", [3, 41, 2026])
def test_vectorized_sparse_detection_metrics_match_dense_on_random_ties_and_zeros(seed):
    rng = np.random.default_rng(seed)
    observed = rng.choice([0.0, 1.0, 2.0], size=(37, 19), p=[0.72, 0.24, 0.04])
    predicted = rng.choice([0.0, 0.0, 0.1, 0.5, 1.0, 3.0], size=(37, 19))
    observed[:, 0] = 0
    observed[:, 1] = 1
    predicted[:, 2] = 0
    expected = _detection_metrics(observed, predicted)
    actual = _sparse_detection_metrics(sparse.csr_matrix(observed), sparse.csr_matrix(predicted))
    for actual_values, expected_values in zip(actual, expected):
        assert actual_values == pytest.approx(expected_values, nan_ok=True)


def test_sparse_detection_metrics_support_an_entirely_zero_prediction_block():
    observed = np.asarray([[1, 0], [0, 1], [1, 1], [0, 0]], dtype=float)
    predicted = np.zeros_like(observed)
    expected = _detection_metrics(observed, predicted)
    actual = _sparse_detection_metrics(sparse.csr_matrix(observed), sparse.csr_matrix(predicted))
    for actual_values, expected_values in zip(actual, expected):
        assert actual_values == pytest.approx(expected_values, nan_ok=True)


@pytest.mark.parametrize("matrix_format", [sparse.csr_matrix, sparse.csc_matrix, np.asarray])
def test_h5ad_feature_block_reads_requested_axes_in_order(tmp_path, matrix_format):
    source = np.asarray([[1., 0., 3., 0.], [0., 2., 0., 4.], [5., 0., 6., 0.]])
    adata = ad.AnnData(matrix_format(source),
        obs=pd.DataFrame(index=["r0", "r1", "r2"]),
        var=pd.DataFrame(index=["f0", "f1", "f2", "f3"]))
    path = tmp_path / "block.h5ad"
    adata.write_h5ad(path)
    rows, columns = np.asarray([2, 0]), np.asarray([3, 0, 2])
    actual = _read_h5ad_feature_block(path, rows, columns)
    actual = actual.toarray() if sparse.issparse(actual) else actual
    assert np.array_equal(actual, source[np.ix_(rows, columns)])


def test_spot_capacity_transfer_is_summed_by_spot_for_auxiliary_evaluation(tmp_path):
    predicted = ad.AnnData(np.asarray([[1., 0., 2.], [0., 3., 1.], [4., 1., 0.]]),
        obs=pd.DataFrame({"reference_id": ["r1", "r2", "r3"],
                          "spatial_id": ["p1", "p1", "p2"]},
            index=["assignment:0", "assignment:1", "assignment:2"]),
        var=pd.DataFrame(index=["g1", "g2", "g3"]))
    predicted.uns["spatialmapkit_transfer"] = {
        "value_semantics": "selected_original_measurements", "generated_values": False,
        "task": "spot_capacity", "expected_spatial_ids": ["p1", "p2", "p3"]}
    predicted_path = tmp_path / "spot_prediction.h5ad"
    predicted.write_h5ad(predicted_path)
    observed = ad.AnnData(np.asarray([[1., 4., 0.], [0., 0., 0.], [3., 1., 3.]]),
        obs=pd.DataFrame(index=["p2", "p3", "p1"]), var=pd.DataFrame(index=["g2", "g1", "g3"]))
    observed_path = tmp_path / "spot_observed.h5ad"
    observed.write_h5ad(observed_path)

    report = evaluate_modality(predicted_path, observed_path, evidence="generated_auxiliary", block_features=2)
    assert report["task"] == "spot_capacity"
    assert report["spatial_ids"] == ["p1", "p2", "p3"]
    assert report["prediction_rows"] == 3 and report["spatial_units"] == 3
    assert report["prediction_aggregation"] == "sum selected reference measurements by spatial_id"
    assert report["mse"] == 0
    heldout_prediction = predicted[:, ["g3"]].copy()
    heldout_prediction.uns["spatialmapkit_transfer"].update(feature_split_id="toy_rna_v1",
        feature_split_role="paired_reference_rna_transfer_only", matching_features=["g1", "g2"],
        heldout_features=["g3"])
    heldout_prediction_path = tmp_path / "spot_heldout_prediction.h5ad"
    heldout_prediction.write_h5ad(heldout_prediction_path)
    heldout_observed = observed[:, ["g3"]].copy()
    heldout_observed.uns["spatialmapkit_feature_split"] = {"split_id": "toy_rna_v1",
        "role": "evaluator_only_spatial_rna", "matching_features": ["g1", "g2"],
        "heldout_features": ["g3"]}
    heldout_observed_path = tmp_path / "spot_heldout_observed.h5ad"
    heldout_observed.write_h5ad(heldout_observed_path)
    heldout_report = evaluate_modality(heldout_prediction_path, heldout_observed_path,
        evidence="heldout_features", block_features=2)
    assert heldout_report["evidence"] == "heldout_features"
    assert heldout_report["feature_split_id"] == "toy_rna_v1"
    assert heldout_report["prediction_value_semantics"] == "sum_selected_original_measurements_by_spatial_id"
    assert heldout_report["prediction_generated_values_declared"] is True
    with pytest.raises(ContractError, match="frozen split metadata"):
        evaluate_modality(predicted_path, observed_path, evidence="heldout_features", block_features=2)
    with pytest.raises(ContractError, match="generated_auxiliary"):
        evaluate_modality(predicted_path, observed_path, evidence="paired_measured_modality")


def test_generic_feature_holdout_evaluates_only_frozen_evaluator_features(tmp_path):
    prediction = ad.AnnData(sparse.csr_matrix([[3., 1., 7.], [0., 4., 2.], [2., 5., 9.]]),
        obs=pd.DataFrame(index=["assignment:0", "assignment:1", "assignment:2"]),
        var=pd.DataFrame(index=["g2", "g1", "g3"]))
    prediction.obs["spatial_id"] = ["s2", "s1", "s3"]
    prediction.uns["spatialmapkit_transfer"] = {
        "generated_values": False, "value_semantics": "selected_original_measurements",
        "task": "cell_unique", "feature_holdout": {
            "operation": "spatial_feature_holdout_prepare", "schema_version": 1,
            "dataset_id": "toy", "role": "mapping_input_spatial_training_features",
            "feature_seed": 17, "holdout_fraction": 0.34,
            "training_feature_ids": ["g1", "g2"], "heldout_feature_ids": ["g3"],
            "mapping_input_forbidden": False}}
    prediction.uns["spatialmapkit_assignment"] = {"shared_features": ["g1", "g2"]}
    prediction_path = tmp_path / "generic_holdout_prediction.h5ad"
    prediction.write_h5ad(prediction_path)

    observed = ad.AnnData(sparse.csr_matrix([[2.], [9.], [7.]]),
        obs=pd.DataFrame(index=["s1", "s3", "s2"]), var=pd.DataFrame(index=["g3"]))
    observed.uns["spatialmapkit_feature_holdout"] = {
        "operation": "spatial_feature_holdout_prepare", "schema_version": 1,
        "dataset_id": "toy", "role": "evaluator_only_spatial_features",
        "feature_seed": 17, "holdout_fraction": 0.34,
        "training_feature_ids": ["g1", "g2"], "heldout_feature_ids": ["g3"],
        "mapping_input_forbidden": True}
    observed_path = tmp_path / "generic_holdout_truth.h5ad"
    observed.write_h5ad(observed_path)

    report = evaluate_modality(prediction_path, observed_path, evidence="heldout_features")
    assert report["feature_ids"] == ["g3"]
    assert report["feature_holdout_dataset_id"] == "toy"
    assert report["mean_pearson"] == pytest.approx(1)
    assert report["mse"] == 0

    prediction.uns["spatialmapkit_assignment"]["shared_features"] = ["g1", "g3"]
    prediction.write_h5ad(tmp_path / "leaked_holdout_prediction.h5ad")
    with pytest.raises(ContractError, match="frozen mapping and evaluator split provenance"):
        evaluate_modality(tmp_path / "leaked_holdout_prediction.h5ad", observed_path,
                          evidence="heldout_features")


def test_modality_evaluation_rejects_missing_axes_generated_claims_and_budget(tmp_path):
    predicted, measured = make_pair(tmp_path)
    measured[:, :2].write_h5ad(tmp_path / "partial.h5ad")
    with pytest.raises(ContractError, match="identical feature IDs"):
        evaluate_modality(tmp_path / "predicted.h5ad", tmp_path / "partial.h5ad", evidence="paired_measured_modality")
    with pytest.raises(ResourceLimit, match="memory_mib"):
        evaluate_modality(tmp_path / "predicted.h5ad", tmp_path / "truth.h5ad", evidence="paired_measured_modality", memory_mib=1)
    predicted.uns["spatialmapkit_transfer"]["generated_values"] = True
    predicted.write_h5ad(tmp_path / "generated.h5ad")
    with pytest.raises(ContractError, match="original-value transfer"):
        evaluate_modality(tmp_path / "generated.h5ad", tmp_path / "truth.h5ad", evidence="paired_measured_modality")
    report = evaluate_modality(tmp_path / "generated.h5ad", tmp_path / "truth.h5ad", evidence="generated_auxiliary")
    assert report["evidence"] == "generated_auxiliary"


def test_campaign_retains_one_modality_failure_without_discarding_another(tmp_path, monkeypatch):
    from spatialmapkit.benchmark import evaluate_campaign, run_campaign
    from spatialmapkit.examples import create_example
    monkeypatch.setenv("PYTHONPATH", str(Path(__file__).resolve().parents[1] / "src"))
    root = tmp_path / "example"
    create_example(root)
    run_manifest = tmp_path / "run.json"
    run_manifest.write_text(json.dumps({"schema_version": 1, "total_timeout_seconds": 300,
        "cases": [{"case_id": "paired_a", "dataset_id": "synthetic", "config": "example/mapping.json"},
                  {"case_id": "paired_b", "dataset_id": "synthetic", "config": "example/mapping.json"}]}))
    assert run_campaign(run_manifest, tmp_path / "campaign")["completed"] == 2
    truth = ad.read_h5ad(tmp_path / "campaign/paired_a/transferred_protein.h5ad")
    truth.obs_names = truth.obs["spatial_id"].tolist()
    truth.write_h5ad(tmp_path / "protein_truth.h5ad")
    evaluator = tmp_path / "evaluator.json"
    evaluator.write_text(json.dumps({"schema_version": 1, "cases": [
        {"case_id": "paired_a", "dataset_id": "synthetic", "run_directory": "campaign/paired_a",
         "identity_truth": "example/identity_truth.json", "modality_truth": {
            "protein": {"observed": "protein_truth.h5ad", "evidence": "paired_measured_modality"},
            "atac": {"observed": "missing_atac.h5ad", "evidence": "paired_measured_modality"}}},
        {"case_id": "paired_b", "dataset_id": "synthetic", "run_directory": "campaign/paired_b",
         "modality_truth": {"protein": {"observed": "protein_truth.h5ad", "evidence": "paired_measured_modality"}}}]}))
    report = evaluate_campaign(evaluator, tmp_path / "evaluation.json")
    case = report["cases"][0]
    assert report["scored"] == 2, report
    assert case["metric"]["value"] == 1
    assert case["modality_metrics"]["protein"]["mse"] == 0
    assert "atac" in case["evaluation_errors"] and "atac" not in case["modality_metrics"]
    assert not report["undefined_or_failed_scores_filled"]
    comparison = report["common_domain_modality_comparisons"][0]
    assert comparison["dataset_id"] == "synthetic" and comparison["modality"] == "protein"
    assert comparison["common_spatial_ids"] == [f"cell:{i}" for i in range(6)]
    assert comparison["common_valid_correlation_feature_ids"]
    assert all(item["common_valid_correlation_features"] == len(comparison["common_valid_correlation_feature_ids"])
               for item in comparison["cases"])
    assert all(item["undefined_correlation_features_excluded"] == 5 - len(comparison["common_valid_correlation_feature_ids"])
               for item in comparison["cases"])
    assert comparison["common_detection_ap_feature_ids"]
    assert comparison["common_detection_auroc_feature_ids"]
    assert all(item["common_detection_ap_features"] == len(comparison["common_detection_ap_feature_ids"])
               for item in comparison["cases"])
    assert all(item["common_detection_auroc_features"] == len(comparison["common_detection_auroc_feature_ids"])
               for item in comparison["cases"])
    assert all(item["common_mean_average_precision"] == pytest.approx(1)
               and item["common_mean_auroc"] == pytest.approx(1) for item in comparison["cases"])
