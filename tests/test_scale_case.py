from spatialmapkit.scale_acceptance import run_scale_case


def test_product_scale_case_checks_planted_optimum_and_supervisor(tmp_path, monkeypatch):
    from pathlib import Path
    monkeypatch.setenv("PYTHONPATH", str(Path(__file__).resolve().parents[1] / "src"))
    report = run_scale_case(tmp_path / "case", n_spatial=12, n_reference=100, candidates=4, features=5)
    assert report["known_optimum_recovered"] is True
    assert report["workflow"]["assignments"] == 12
    assert report["resource_usage"]["worker_exit_code"] == 0
    assert report["biological_accuracy_claim"] is False
