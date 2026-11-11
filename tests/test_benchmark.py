import json
from pathlib import Path

import pytest

from spatialmapkit.benchmark import evaluate_campaign, frozen_group_split, read_manifest, run_campaign
from spatialmapkit.errors import ContractError
from spatialmapkit.examples import create_example


def test_frozen_splits_keep_donor_groups_together():
    units = {"sample1": "d1", "sample2": "d1", "sample3": "d2", "sample4": "d3", "sample5": "d4"}
    split = frozen_group_split(units, group_kind="donor", seed=1)
    assert split == frozen_group_split(units, group_kind="donor", seed=1)
    assert split["units"]["sample1"] == split["units"]["sample2"]
    assert split["group_by_unit"]["sample1"] == "d1"
    assert set(split["units"].values()) == {"train", "validation", "test"}
    with pytest.raises(ContractError, match="three independent"):
        frozen_group_split({"s1": "d1", "s2": "d1"}, group_kind="donor")


def test_split_bound_campaign_selects_partition_and_evaluator_must_match(tmp_path, monkeypatch):
    monkeypatch.setenv("PYTHONPATH", str(Path(__file__).resolve().parents[1] / "src"))
    example = tmp_path / "example"
    create_example(example)
    split = frozen_group_split({"sample_a": "donor_a", "sample_b": "donor_b", "sample_c": "donor_c",
                                "sample_d": "donor_d", "sample_e": "donor_e"}, group_kind="donor", seed=1)
    (tmp_path / "split.json").write_text(json.dumps(split))
    heldout = next(unit for unit, partition in split["units"].items() if partition == "test")
    binding = {"split_manifest": "split.json", "unit_id": heldout}
    campaign = tmp_path / "campaign.json"
    campaign.write_text(json.dumps({"schema_version": 1, "partition": "test", "total_timeout_seconds": 300,
        "cases": [{"case_id": "heldout", "dataset_id": "demo", "config": "example/mapping.json", **binding}]}))
    report = run_campaign(campaign, tmp_path / "campaign")
    assert report["completed"] == 1
    assert report["cases"][0]["split_binding"]["partition"] == "test"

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
    assert report["cases"][0]["status"] == "failed"
    assert report["truth_read"] is False
    evaluation = tmp_path / "evaluator.json"
    evaluation.write_text(json.dumps({"schema_version": 1, "cases": [
        {"case_id": "valid", "dataset_id": "synthetic", "run_directory": "campaign/valid", "identity_truth": "example/identity_truth.json"},
        {"case_id": "budget_failure", "dataset_id": "synthetic", "run_directory": "campaign/budget_failure", "identity_truth": "example/identity_truth.json"}]}))
    scored = evaluate_campaign(evaluation, tmp_path / "evaluation.json")
    assert scored["scored"] == 1
    assert scored["cases"][0]["metric"]["value"] == 1
    assert scored["cases"][1]["status"] == "unscored"
    assert scored["composite_ranking"] is None
