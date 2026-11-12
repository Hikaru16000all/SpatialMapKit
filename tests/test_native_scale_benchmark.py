import json

from spatialmapkit.benchmark import evaluate_campaign, run_campaign
from spatialmapkit.scale_acceptance import prepare_native_method_scale_case


def test_native_scale_preparation_keeps_truth_in_separate_evaluator(tmp_path, monkeypatch):
    from pathlib import Path

    monkeypatch.setenv("PYTHONPATH", str(Path(__file__).resolve().parents[1] / "src"))
    data_parent = tmp_path / "data"
    data_parent.mkdir()
    output_parent = tmp_path / "outputs"
    output_parent.mkdir()
    prepared = prepare_native_method_scale_case(data_parent / "scale_v1",
        output_parent / "scale_v1", n_spatial=12, n_reference=100, features=50,
        methods=("pearson", "cosine"), memory_gib=4, disk_gib=0.1,
        timeout_seconds=180, max_output_gib=1)

    run_manifest = json.loads(Path(prepared["run_manifest"]).read_text())
    evaluator_manifest = json.loads(Path(prepared["evaluator_manifest"]).read_text())
    assert [case["case_id"] for case in run_manifest["cases"]] == ["pearson", "cosine"]
    assert all("truth" not in json.dumps(case).lower() for case in run_manifest["cases"])
    assert all("identity_truth" in case for case in evaluator_manifest["cases"])
    for case in run_manifest["cases"]:
        method_config = json.loads((Path(prepared["run_manifest"]).parent / case["config"]).read_text())
        assert "synthetic_identity_truth" not in json.dumps(method_config)
    run_operation = json.loads((Path(prepared["run_manifest"]).parent / "run_operation.json").read_text())
    assert run_operation["budget"]["memory_gib"] == 5

    campaign = run_campaign(prepared["run_manifest"], output_parent / "scale_v1" / "campaign")
    assert campaign["completed"] == 2 and campaign["truth_read"] is False
    evaluation_parent = output_parent / "scale_v1" / "evaluation"
    evaluation_parent.mkdir()
    report = evaluate_campaign(prepared["evaluator_manifest"], evaluation_parent / "evaluation.json")
    assert report["scored"] == 2 and report["composite_ranking"] is None
    assert all(case["metric"]["value"] == 1 for case in report["cases"])
