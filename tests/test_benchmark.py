import json
import os
from pathlib import Path
import subprocess
import sys

import anndata as ad
import numpy as np
import pandas as pd
import pytest

from spatialmapkit.benchmark import (evaluate_campaign, frozen_group_split, prepare_split_dataset,
    read_manifest, run_campaign, validate_standalone_split_mapping)
from spatialmapkit.benchmark_ops import run_benchmark_operation
from spatialmapkit.errors import ContractError, ResourceLimit
from spatialmapkit.evaluation import label_transfer_metrics
from spatialmapkit.examples import create_example
from spatialmapkit.matching import MappingResult
from spatialmapkit.runner import run_bounded


def test_frozen_splits_keep_donor_groups_together():
    units = {"sample1": "d1", "sample2": "d1", "sample3": "d2", "sample4": "d3", "sample5": "d4"}
    split = frozen_group_split(units, group_kind="donor", seed=1)
    assert split == frozen_group_split(units, group_kind="donor", seed=1)
    assert split["units"]["sample1"] == split["units"]["sample2"]
    assert split["group_by_unit"]["sample1"] == "d1"
    assert set(split["units"].values()) == {"train", "validation", "test"}
    with pytest.raises(ContractError, match="three independent"):
        frozen_group_split({"s1": "d1", "s2": "d1"}, group_kind="donor")


def test_split_dataset_materializes_only_requested_partition_and_unit(tmp_path):
    sample_ids = ["sample_a", "sample_b", "sample_c", "sample_d", "sample_e"]
    split = frozen_group_split({sample: f"donor_{sample[-1]}" for sample in sample_ids},
                               group_kind="donor", seed=1)
    split_path = tmp_path / "split.json"
    split_path.write_text(json.dumps(split))
    source = ad.AnnData(np.arange(15, dtype=np.float32).reshape(5, 3),
        obs=pd.DataFrame({"sample_id": sample_ids, "truth_label": ["hidden"] * 5,
                          "batch": ["b1", "b2", "b1", "b2", "b1"]},
            index=[f"cell_{i}" for i in range(5)]),
        var=pd.DataFrame(index=["g1", "g2", "g3"]),
        obsm={"spatial": np.arange(10, dtype=float).reshape(5, 2)})
    source.uns["source_marker"] = "kept"
    source.uns["identity_truth"] = {"cell_0": "hidden_reference"}
    source_path = tmp_path / "source.h5ad"
    source.write_h5ad(source_path)

    for partition in ("train", "validation", "test"):
        output_path = tmp_path / f"{partition}.h5ad"
        report = prepare_split_dataset(source_path, split_path, output_path,
            unit_column="sample_id", partition=partition, memory_mib=128,
            include_obs_columns=["batch"])
        selected = ad.read_h5ad(output_path)
        expected_units = {unit for unit, assigned in split["units"].items() if assigned == partition}
        assert set(selected.obs["sample_id"]) == expected_units
        assert report["selected_observations"] == len(expected_units)
        assert selected.uns["spatialmapkit_frozen_split"]["partition"] == partition
        assert selected.obs.columns.tolist() == ["sample_id", "batch"]
        assert "truth_label" not in selected.obs and "source_marker" not in selected.uns
        assert "identity_truth" not in selected.uns
        assert np.array_equal(selected.obsm["spatial"], source[selected.obs_names].obsm["spatial"])
        assert selected.var_names.tolist() == ["g1", "g2", "g3"]
        assert np.array_equal(selected.X, source[selected.obs_names].X)

    test_unit = next(unit for unit, assigned in split["units"].items() if assigned == "test")
    one_unit_path = tmp_path / "one_test_unit.h5ad"
    one_unit = prepare_split_dataset(source_path, split_path, one_unit_path,
        unit_column="sample_id", partition="test", unit_id=test_unit, memory_mib=128)
    assert one_unit["selected_units"] == [test_unit]
    with pytest.raises(ContractError, match="belongs to"):
        prepare_split_dataset(source_path, split_path, tmp_path / "wrong.h5ad",
            unit_column="sample_id", partition="train", unit_id=test_unit, memory_mib=128)


def test_split_dataset_rejects_unknown_units_and_insufficient_memory(tmp_path):
    split = frozen_group_split({"a": "d1", "b": "d2", "c": "d3"}, group_kind="donor")
    split_path = tmp_path / "split.json"
    split_path.write_text(json.dumps(split))
    samples = ["a"] * 254 + ["b", "other"]
    data = ad.AnnData(np.ones((256, 256)), obs=pd.DataFrame({"sample": samples},
        index=[f"cell_{i}" for i in range(256)]),
        var=pd.DataFrame(index=[f"g{i}" for i in range(256)]))
    source = tmp_path / "source.h5ad"
    data.write_h5ad(source)
    with pytest.raises(ContractError, match="absent from frozen split"):
        prepare_split_dataset(source, split_path, tmp_path / "unknown.h5ad",
            unit_column="sample", partition="train", memory_mib=128)
    data.obs["sample"] = ["a"] * 254 + ["b", "c"]
    data.write_h5ad(source)
    with pytest.raises(ResourceLimit, match="memory estimate"):
        prepare_split_dataset(source, split_path, tmp_path / "small_budget.h5ad",
            unit_column="sample", partition="train", memory_mib=1)


def test_split_bound_campaign_selects_partition_and_evaluator_must_match(tmp_path, monkeypatch):
    monkeypatch.setenv("PYTHONPATH", str(Path(__file__).resolve().parents[1] / "src"))
    example = tmp_path / "example"
    create_example(example)
    split = frozen_group_split({"sample_a": "donor_a", "sample_b": "donor_b", "sample_c": "donor_c",
                                "sample_d": "donor_d", "sample_e": "donor_e"}, group_kind="donor", seed=1)
    split_path = tmp_path / "split.json"
    split_path.write_text(json.dumps(split))
    heldout = next(unit for unit, partition in split["units"].items() if partition == "test")
    example_data = example
    reference = ad.read_h5ad(example_data / "reference_rna.h5ad")
    train_units = [unit for unit, partition in split["units"].items() if partition == "train"]
    reference.obs["sample_id"] = [train_units[index % len(train_units)] for index in range(reference.n_obs)]
    reference_source = example_data / "reference_with_units.h5ad"
    reference.write_h5ad(reference_source)
    spatial = ad.read_h5ad(example_data / "spatial.h5ad")
    spatial.obs["sample_id"] = [heldout] * spatial.n_obs
    spatial_source = example_data / "spatial_with_units.h5ad"
    spatial.write_h5ad(spatial_source)
    train_reference = example_data / "reference_train.h5ad"
    test_spatial = example_data / "spatial_test.h5ad"
    prepare_split_dataset(reference_source, split_path, train_reference,
        unit_column="sample_id", partition="train", memory_mib=128)
    prepare_split_dataset(spatial_source, split_path, test_spatial,
        unit_column="sample_id", partition="test", unit_id=heldout, memory_mib=128)
    config = json.loads((example_data / "mapping.json").read_text())
    config.update(spatial=str(test_spatial), reference=str(train_reference), paired_modalities={})
    config_path = example_data / "split_mapping.json"
    config_path.write_text(json.dumps(config))
    binding = {"split_manifest": "split.json", "unit_id": heldout}
    campaign = tmp_path / "campaign.json"
    campaign.write_text(json.dumps({"schema_version": 1, "partition": "test", "total_timeout_seconds": 300,
        "cases": [{"case_id": "heldout", "dataset_id": "demo", "config": "example/split_mapping.json", **binding}]}))
    report = run_campaign(campaign, tmp_path / "campaign")
    assert report["completed"] == 1
    assert report["cases"][0]["split_binding"]["partition"] == "test"

    standalone_directory = tmp_path / "standalone" / "heldout"
    standalone_directory.parent.mkdir()
    standalone_config = dict(config, output=str(standalone_directory))
    standalone_config_path = example_data / "standalone_mapping.json"
    standalone_config_path.write_text(json.dumps(standalone_config))
    run_bounded(standalone_config_path, standalone_config)
    standalone_evaluator = tmp_path / "standalone_evaluator.json"
    standalone_evaluator.write_text(json.dumps({"schema_version": 1, "partition": "test", "cases": [{
        "case_id": "heldout", "dataset_id": "demo", "run_directory": "standalone/heldout",
        "identity_truth": "example/identity_truth.json", "split_manifest": "split.json", "unit_id": heldout}]}))
    standalone_report = evaluate_campaign(standalone_evaluator, tmp_path / "standalone_evaluation.json")
    assert standalone_report["cases"][0]["status"] == "evaluated"
    assert standalone_report["cases"][0]["split_validation_mode"] == \
        "standalone_run_config_and_frozen_input_artifacts"
    spot_config = dict(standalone_config, task="spot_capacity", capacities=[2, 0, 1, 0, 0, 0])
    query_ids = list(ad.read_h5ad(test_spatial).obs_names)
    reference_ids = list(ad.read_h5ad(train_reference).obs_names)
    spot_mapping = MappingResult((query_ids[0], query_ids[0], query_ids[2]), tuple(reference_ids[:3]),
        (1.0, 0.9, 0.8), "spot_capacity", {})
    validate_standalone_split_mapping(spot_mapping, spot_config, standalone_report["cases"][0]["split_binding"])
    with pytest.raises(ContractError, match="frozen query capacities"):
        validate_standalone_split_mapping(MappingResult((query_ids[0], query_ids[0]), tuple(reference_ids[:2]),
            (1.0, 0.9), "spot_capacity", {}), spot_config,
            standalone_report["cases"][0]["split_binding"])

    leaking = dict(config, reference=str(test_spatial))
    leaking_path = example_data / "leaking_mapping.json"
    leaking_path.write_text(json.dumps(leaking))
    rejected = tmp_path / "leaking_campaign.json"
    rejected.write_text(json.dumps({"schema_version": 1, "partition": "test", "cases": [
        {"case_id": "heldout", "dataset_id": "demo", "config": "example/leaking_mapping.json", **binding}]}))
    with pytest.raises(ContractError, match="frozen train split provenance"):
        run_campaign(rejected, tmp_path / "leaking_runs")

    wrong_partition = tmp_path / "wrong_partition.json"
    wrong_partition.write_text(json.dumps({"schema_version": 1, "partition": "train", "cases": [
        {"case_id": "heldout", "dataset_id": "demo", "config": "example/mapping.json", **binding}]}))
    with pytest.raises(ContractError, match="assigned to test"):
        read_manifest(wrong_partition, "run")

    evaluator = tmp_path / "evaluator.json"
    alternate = None
    for seed in range(2, 100):
        candidate = frozen_group_split({"sample_a": "donor_a", "sample_b": "donor_b", "sample_c": "donor_c",
                                        "sample_d": "donor_d", "sample_e": "donor_e"}, group_kind="donor", seed=seed)
        if next(unit for unit, partition in candidate["units"].items() if partition == "test") != heldout:
            alternate = candidate
            break
    assert alternate is not None
    (tmp_path / "alternate-split.json").write_text(json.dumps(alternate))
    wrong_binding = {"split_manifest": "alternate-split.json", "unit_id": next(
        unit for unit, partition in alternate["units"].items() if partition == "test")}
    evaluator.write_text(json.dumps({"schema_version": 1, "partition": "test", "cases": [
        {"case_id": "heldout", "dataset_id": "demo", "run_directory": "campaign/heldout",
         "identity_truth": "example/identity_truth.json", **wrong_binding}]}))
    scored = evaluate_campaign(evaluator, tmp_path / "mismatched-evaluation.json")
    assert scored["cases"][0]["status"] == "unscored"
    assert "split binding" in scored["cases"][0]["reason"]


def test_method_manifest_cannot_contain_evaluator_truth(tmp_path):
    manifest = tmp_path / "run.json"
    manifest.write_text(json.dumps({"schema_version": 1, "cases": [], "identity_truth": "secret"}))
    with pytest.raises(ContractError, match="evaluator truth"):
        read_manifest(manifest, "run")


def test_campaign_preserves_independent_failure_and_separate_evaluation(tmp_path, monkeypatch):
    monkeypatch.setenv("PYTHONPATH", str(Path(__file__).resolve().parents[1] / "src"))
    example = tmp_path / "example"
    create_example(example)
    wrong = json.loads((example / "mapping.json").read_text())
    wrong["budget"]["memory_gib"] = 0.001
    (example / "blocked.json").write_text(json.dumps(wrong))
    manifest = tmp_path / "campaign.json"
    manifest.write_text(json.dumps({"schema_version": 1, "total_timeout_seconds": 300, "cases": [
        {"case_id": "budget_failure", "dataset_id": "synthetic", "config": "example/blocked.json"},
        {"case_id": "valid", "dataset_id": "synthetic", "config": "example/mapping.json"}]}))
    report = run_campaign(manifest, tmp_path / "campaign")
    assert report["completed"] == 1 and report["total"] == 2
    assert report["cases"][0]["status"] == "preflight_failed"
    assert report["truth_read"] is False
    resource_rows = {row["case_id"]: row for row in report["resource_summary"]["cases"]}
    assert resource_rows["valid"]["estimated_working_bytes"] > 0
    assert resource_rows["valid"]["sampled_peak_tree_rss_bytes"] > 0
    assert resource_rows["valid"]["wall_seconds"] > 0
    assert resource_rows["valid"]["output_bytes"] > 0
    assert resource_rows["budget_failure"]["status"] == "preflight_failed"
    assert resource_rows["budget_failure"]["estimated_working_bytes"] is None
    evaluation = tmp_path / "evaluator.json"
    evaluation.write_text(json.dumps({"schema_version": 1, "cases": [
        {"case_id": "valid", "dataset_id": "synthetic", "run_directory": "campaign/valid", "identity_truth": "example/identity_truth.json"},
        {"case_id": "budget_failure", "dataset_id": "synthetic", "run_directory": "campaign/budget_failure", "identity_truth": "example/identity_truth.json"}]}))
    scored = evaluate_campaign(evaluation, tmp_path / "evaluation.json")
    assert scored["scored"] == 1
    assert scored["cases"][0]["metric"]["value"] == 1
    assert scored["cases"][1]["status"] == "unscored"
    assert scored["composite_ranking"] is None


def test_identity_comparison_uses_consistent_common_query_domain(tmp_path, monkeypatch):
    monkeypatch.setenv("PYTHONPATH", str(Path(__file__).resolve().parents[1] / "src"))
    example = tmp_path / "example"
    create_example(example)
    run_manifest = tmp_path / "run.json"
    run_manifest.write_text(json.dumps({"schema_version": 1, "cases": [
        {"case_id": "method_a", "dataset_id": "shared_dataset", "config": "example/mapping.json"}]}))
    run_campaign(run_manifest, tmp_path / "runs")

    truth_a = json.loads((example / "identity_truth.json").read_text())
    truth_b = dict(truth_a)
    first_id = next(iter(truth_a))
    second_id = next(spatial_id for spatial_id in truth_a if spatial_id != first_id)
    truth_b[second_id] = "deliberately_conflicting_reference"
    (tmp_path / "truth_a.json").write_text(json.dumps({first_id: truth_a[first_id], second_id: truth_a[second_id]}))
    (tmp_path / "truth_b.json").write_text(json.dumps(truth_b))
    evaluator = tmp_path / "evaluate.json"
    evaluator.write_text(json.dumps({"schema_version": 1, "cases": [
        {"case_id": "method_a", "dataset_id": "shared_dataset", "run_directory": "runs/method_a", "identity_truth": "truth_a.json"},
        {"case_id": "method_b", "dataset_id": "shared_dataset", "run_directory": "runs/method_a", "identity_truth": "truth_b.json"}]}))

    report = evaluate_campaign(evaluator, tmp_path / "evaluation.json")
    comparison = report["common_domain_identity_comparisons"][0]
    assert comparison["common_spatial_ids"] == [first_id]
    assert comparison["predicted_and_annotated_by_all_total"] == 2
    assert comparison["truth_disagreement_excluded"] == 1
    assert [case["common_domain_total"] for case in comparison["cases"]] == [1, 1]
    assert [case["common_domain_accuracy"] for case in comparison["cases"]] == [1.0, 1.0]
    assert comparison["cases"][0]["method"] == "pearson"
    assert comparison["cases"][0]["method_provenance"]["project_route"] == "pearson"


def test_benchmark_evaluator_reads_transferred_heldout_rna(tmp_path):
    example = tmp_path / "example"
    example.mkdir()
    spatial = ad.AnnData(np.asarray([[1., 0.], [0., 1.]], dtype=np.float32),
        obs=pd.DataFrame(index=["q1", "q2"]), var=pd.DataFrame(index=["g1", "g2"]))
    reference = ad.AnnData(np.asarray([[1., 0.], [0., 1.], [1., 1.]], dtype=np.float32),
        obs=pd.DataFrame(index=["r1", "r2", "r3"]), var=pd.DataFrame(index=["g1", "g2"]))
    paired_rna = ad.AnnData(np.asarray([[10.], [20.], [30.]], dtype=np.float32),
        obs=pd.DataFrame(index=["r1", "r2", "r3"]), var=pd.DataFrame(index=["heldout_gene"]))
    observed_rna = ad.AnnData(np.asarray([[10.], [20.]], dtype=np.float32),
        obs=pd.DataFrame(index=["q1", "q2"]), var=pd.DataFrame(index=["heldout_gene"]))
    observed_rna.uns["spatialmapkit_feature_holdout"] = {
        "operation": "spatial_feature_holdout_prepare", "schema_version": 1,
        "dataset_id": "synthetic_rna", "role": "evaluator_only_spatial_features",
        "mapping_input_forbidden": True, "feature_seed": 7, "holdout_fraction": .5,
        "training_feature_ids": ["g1", "g2"], "heldout_feature_ids": ["heldout_gene"]}
    spatial.write_h5ad(example / "spatial.h5ad")
    reference.write_h5ad(example / "reference.h5ad")
    paired_rna.write_h5ad(example / "paired_rna.h5ad")
    observed_rna.write_h5ad(example / "observed_rna.h5ad")

    config = {"schema_version": 1, "task": "cell_unique", "method": "pearson",
        "spatial": "spatial.h5ad", "reference": "reference.h5ad",
        "paired_modalities": {"rna": "paired_rna.h5ad"}, "output": "unused_run",
        "budget": {"memory_gib": 1, "disk_gib": 0.001, "threads": 1,
                    "timeout_seconds": 60, "max_output_gib": 0.1}}
    (example / "mapping.json").write_text(json.dumps(config))
    run_manifest = tmp_path / "run_manifest.json"
    run_manifest.write_text(json.dumps({"schema_version": 1, "cases": [
        {"case_id": "rna_transfer", "dataset_id": "synthetic_rna", "config": "example/mapping.json"}]}))
    run = tmp_path / "runs"
    outcome = run_campaign(run_manifest, run)
    assert outcome["completed"] == 1
    assert (run / "rna_transfer" / "selected_reference_rna.h5ad").is_file()
    assert (run / "rna_transfer" / "transferred_rna.h5ad").is_file()

    evaluator = tmp_path / "evaluator.json"
    evaluator.write_text(json.dumps({"schema_version": 1, "cases": [{
        "case_id": "rna_transfer", "dataset_id": "synthetic_rna",
        "run_directory": "runs/rna_transfer", "modality_truth": {"rna": {
            "observed": "example/observed_rna.h5ad", "evidence": "heldout_features",
            "transfer_job_directory": "transfer_job"}}}]}))
    transfer_run = tmp_path / "transfer_run"
    transfer_run.mkdir()
    transfer_prediction = ad.read_h5ad(run / "rna_transfer" / "transferred_rna.h5ad")
    transfer_prediction.uns["spatialmapkit_transfer"] = {
        "feature_holdout": {"operation": "spatial_feature_holdout_prepare", "schema_version": 1,
            "dataset_id": "synthetic_rna", "role": "mapping_input_spatial_training_features",
            "mapping_input_forbidden": False, "feature_seed": 7, "holdout_fraction": .5,
            "training_feature_ids": ["g1", "g2"],
            "heldout_feature_ids": ["heldout_gene"]}}
    transferred_path = transfer_run / "transferred_rna.h5ad"
    transfer_prediction.write_h5ad(transferred_path)
    transfer_result = {"status": "completed", "operation": "paired_assignment_transfer",
        "all_values_and_axes_exact": True, "evaluator_truth_read": False,
        "prediction": str(transferred_path)}
    (transfer_run / "result.json").write_text(json.dumps(transfer_result))
    mapping_path = (run / "rna_transfer" / "mapping.json").resolve()
    mapping_path.write_text(json.dumps({"task": "cell_unique", "provenance": {"method": "pearson"},
        "assignments": [{"spatial_id": "q1", "reference_id": "r1", "score": 1.0},
                        {"spatial_id": "q2", "reference_id": "r2", "score": 1.0}]}))
    (transfer_run / "run_config.json").write_text(json.dumps({"operation": "paired_assignment_transfer",
        "mapping": str(mapping_path)}))
    transfer_job = tmp_path / "transfer_job"
    transfer_job.mkdir()
    (transfer_job / "outcome.json").write_text(json.dumps({"state": "completed", "result": transfer_result}))
    evaluation_output = tmp_path / "evaluation_operation"
    run_benchmark_operation({"manifest": str(evaluator), "output": str(evaluation_output)},
                            "benchmark_evaluation")
    report = json.loads((evaluation_output / "evaluation.json").read_text())
    case = report["cases"][0]
    assert case["status"] == "evaluated", case.get("evaluation_errors")
    assert case["modality_metrics"]["rna"]["predicted"].endswith("transferred_rna.h5ad")
    assert case["modality_metrics"]["rna"]["mse"] == 0.0
    assert case["evaluation_errors"] == {}
    assert report["code_version"]["git_commit"]
    run_config = json.loads((evaluation_output / "run_config.json").read_text())
    assert run_config["code_version"]["git_commit"] == report["code_version"]["git_commit"]

    run_config_path = transfer_run / "run_config.json"
    transfer_run_config = json.loads(run_config_path.read_text())
    transfer_run_config["mapping"] = str(transfer_run / "other_mapping.json")
    (transfer_run / "other_mapping.json").write_text("{}")
    run_config_path.write_text(json.dumps(transfer_run_config))
    wrong_mapping_output = tmp_path / "evaluation_wrong_mapping"
    run_benchmark_operation({"manifest": str(evaluator), "output": str(wrong_mapping_output)},
                            "benchmark_evaluation")
    wrong_mapping_case = json.loads((wrong_mapping_output / "evaluation.json").read_text())["cases"][0]
    assert wrong_mapping_case["status"] == "unscored"
    assert "provenance does not match" in wrong_mapping_case["evaluation_errors"]["rna"]["reason"]

    transfer_run_config["mapping"] = str(mapping_path)
    run_config_path.write_text(json.dumps(transfer_run_config))
    transfer_prediction.uns["spatialmapkit_transfer"]["feature_holdout"]["heldout_feature_ids"] = ["different_gene"]
    transfer_prediction.write_h5ad(transferred_path)
    split_mismatch_output = tmp_path / "evaluation_split_mismatch"
    run_benchmark_operation({"manifest": str(evaluator), "output": str(split_mismatch_output)},
                            "benchmark_evaluation")
    split_mismatch_case = json.loads((split_mismatch_output / "evaluation.json").read_text())["cases"][0]
    assert split_mismatch_case["status"] == "unscored"
    assert split_mismatch_case["evaluation_errors"]["rna"]["error_type"] == "ContractError"


def test_spot_label_comparison_keeps_all_assigned_references(tmp_path):
    truth = {"label_kind": "cell_type",
             "spatial_label_proportions": {"spot-a": {"A": 0.5, "B": 0.5}, "spot-b": {"A": 1.0}},
             "reference_labels": {"r1": "A", "r2": "B", "r3": "A", "r4": "A",
                                  "r5": "A", "r6": "B", "r7": "A"},
             "label_provenance": {"independence": "reference_dependent", "description": "derived from reference"}}
    (tmp_path / "truth.json").write_text(json.dumps(truth))
    cases = []
    for name, refs in (("first", ["r1", "r2", "r3", "r4"]),
                       ("second", ["r5", "r6", "r7", "missing-label"])):
        mapping = {"task": "spot_capacity", "provenance": {"method": name},
                   "assignments": [{"spatial_id": spot, "reference_id": ref, "score": 1.0}
                                   for spot, ref in zip(["spot-a", "spot-a", "spot-b", "spot-b"], refs)]}
        (tmp_path / f"{name}.json").write_text(json.dumps(mapping))
        cases.append({"case_id": name, "dataset_id": "example", "mapping_file": f"{name}.json",
                      "label_truth": "truth.json"})
    manifest = tmp_path / "evaluate.json"
    manifest.write_text(json.dumps({"schema_version": 1, "cases": cases}))
    report = evaluate_campaign(manifest, tmp_path / "report.json")
    comparison = report["common_domain_label_comparisons"][0]
    assert comparison["common_spatial_ids"] == ["spot-a"]
    assert comparison["reference_label_disagreement_or_missing_excluded"] == 1
    assert [case["metrics"]["covered_mapped_cells"] for case in comparison["cases"]] == [2, 2]
    assert [case["metrics"]["value"] for case in comparison["cases"]] == [0.0, 0.0]
    assert all(case["metrics"]["label_provenance"] == truth["label_provenance"] for case in comparison["cases"])
    assert all(case["label_metrics"]["label_provenance"] == truth["label_provenance"] for case in report["cases"])


def test_legacy_label_truth_defaults_to_unknown_and_bad_provenance_is_rejected():
    mapping = MappingResult(("q1", "q2"), ("r1", "r2"), (1.0, 1.0), "cell_unique", {})
    truth = {"label_kind": "cell_type", "spatial_labels": {"q1": "A", "q2": "B"},
             "reference_labels": {"r1": "A", "r2": "B"}}
    assert label_transfer_metrics(mapping, truth)["label_provenance"]["independence"] == "unknown"
    truth["label_provenance"] = {"independence": "independent", "description": ""}
    with pytest.raises(ContractError, match="label_provenance"):
        label_transfer_metrics(mapping, truth)
    truth["label_provenance"] = None
    with pytest.raises(ContractError, match="label_provenance"):
        label_transfer_metrics(mapping, truth)


def test_external_method_example_runs_in_campaign_and_is_evaluated_separately(tmp_path, monkeypatch):
    project = Path(__file__).resolve().parents[1]
    monkeypatch.setenv("PYTHONPATH", str(project / "src"))
    example = tmp_path / "plugin_case"
    example.mkdir()
    spatial = ad.AnnData(np.asarray([[1., 0.], [0., 1.]], dtype=np.float32),
        obs=pd.DataFrame(index=["query-1", "query-2"]), var=pd.DataFrame(index=["g1", "g2"]))
    reference = ad.AnnData(np.asarray([[1., 0.], [0., 1.], [1., 1.]], dtype=np.float32),
        obs=pd.DataFrame(index=["reference-1", "reference-2", "reference-3"]),
        var=pd.DataFrame(index=["g1", "g2"]))
    spatial.write_h5ad(example / "spatial.h5ad")
    reference.write_h5ad(example / "reference.h5ad")

    producer = subprocess.run([sys.executable, str(project / "examples/method_plugin/native_score_graph.py"),
        str(example / "score_graph")], env=dict(os.environ, PYTHONPATH=str(project / "src")),
        capture_output=True, text=True, timeout=30)
    assert producer.returncode == 0, producer.stderr

    config = {"schema_version": 1, "task": "cell_unique", "method": "native_score_graph",
        "spatial": "spatial.h5ad", "reference": "reference.h5ad", "score_graph": "score_graph",
        "output": "unused_run", "budget": {"memory_gib": 4, "disk_gib": 0.001,
        "threads": 1, "timeout_seconds": 60, "max_output_gib": 0.1}}
    (example / "mapping.json").write_text(json.dumps(config))
    run_manifest = tmp_path / "run_manifest.json"
    run_manifest.write_text(json.dumps({"schema_version": 1, "cases": [
        {"case_id": "external_demo", "dataset_id": "synthetic_plugin", "config": "plugin_case/mapping.json"}]}))
    campaign = tmp_path / "campaign"
    outcome = run_campaign(run_manifest, campaign)
    assert outcome["completed"] == 1 and outcome["truth_read"] is False
    mapping = json.loads((campaign / "external_demo/mapping.json").read_text())
    assert mapping["provenance"]["native_score_manifest"]["method_id"] == "developer_embedding_demo"
    assert [row["reference_id"] for row in mapping["assignments"]] == ["reference-1", "reference-2"]

    truth = {"query-1": "reference-1", "query-2": "reference-2"}
    (example / "identity_truth.json").write_text(json.dumps(truth))
    evaluator = tmp_path / "evaluator.json"
    evaluator.write_text(json.dumps({"schema_version": 1, "cases": [
        {"case_id": "external_demo", "dataset_id": "synthetic_plugin",
         "run_directory": "campaign/external_demo", "identity_truth": "plugin_case/identity_truth.json"}]}))
    scored = evaluate_campaign(evaluator, tmp_path / "evaluation.json")
    assert scored["scored"] == 1
    assert scored["cases"][0]["metric"]["value"] == 1
    assert scored["cases"][0]["method"] == "developer_embedding_demo"
    assert scored["cases"][0]["method_provenance"] == {
        "project_route": "native_score_graph",
        "native_method_id": "developer_embedding_demo",
        "source_version": "example-1.0.0",
        "adaptation": "toy negative squared Euclidean distance",
        "decoder": "scipy_exact_sparse_bipartite_assignment",
        "adapted_unique_decoder": True,
    }


def test_saved_tangram_run_exports_all_positive_native_edges(tmp_path, monkeypatch):
    project = Path(__file__).resolve().parents[1]
    monkeypatch.setenv("PYTHONPATH", str(project / "src"))
    run = tmp_path / "tangram_run"
    run.mkdir()
    (run / "run_config.json").write_text(json.dumps({
        "schema_version": 1, "task": "cell_unique", "method": "tangram",
        "spatial": "spatial.h5ad", "reference": "reference.h5ad",
        "output": str(run), "method_parameters": {"num_epochs": 20, "seed": 17},
        "code_version": {"package_version": "0.1.0.dev1", "git_commit": "source-commit"}}))
    (run / "mapping.json").write_text(json.dumps({
        "assignments": [{"spatial_id": "q1", "reference_id": "r1"},
                        {"spatial_id": "q2", "reference_id": "r2"}],
        "provenance": {"native_version": "1.0.4", "torch_version": "2.5.1",
                       "training_features": ["g1", "g2"]}}))
    (run / "result.json").write_text(json.dumps({"status": "completed"}))
    np.savez_compressed(run / "native_scores.npz",
        scores=np.asarray([[0.5, 0.5, 0.0], [0.0, 0.4, 0.0]], dtype=np.float32),
        support=np.asarray([[True, False, False], [False, True, False]]),
        native_support=np.asarray([[True, True, False], [False, True, False]]),
        spatial_ids=np.asarray(["q1", "q2"]),
        reference_ids=np.asarray(["r1", "r2", "r3"]))

    graph, generated_config, mapping_output = (tmp_path / "graph", tmp_path / "mapping.json",
                                                tmp_path / "mapped")
    producer = subprocess.run([sys.executable, str(project / "examples/method_plugin/tangram_saved_run_to_score_graph.py"),
        str(run), str(graph), str(generated_config), str(mapping_output)],
        env=dict(os.environ, PYTHONPATH=str(project / "src")), capture_output=True, text=True, timeout=30)
    assert producer.returncode == 0, producer.stderr

    from spatialmapkit.score_io import read_score_graph
    rows, columns, scores, manifest = read_score_graph(graph, ["q1", "q2"], ["r1", "r2", "r3"],
                                                       expected_feature_ids=["g1", "g2"])
    assert list(zip(rows.tolist(), columns.tolist())) == [(0, 0), (0, 1), (1, 1)]
    assert np.allclose(scores, [0.5, 0.5, 0.4])
    assert manifest["method_id"] == "external_tangram"
    assert "including positive ties" in manifest["adaptation"]
    config = json.loads(generated_config.read_text())
    assert config["method"] == "native_score_graph"
    assert config["score_graph"] == str(graph.resolve())
    assert config["output"] == str(mapping_output.resolve())
