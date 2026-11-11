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
    assert set(split["units"].values()) == {"train", "validation", "test"}
    with pytest.raises(ContractError, match="three independent"):
        frozen_group_split({"s1": "d1", "s2": "d1"}, group_kind="donor")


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
