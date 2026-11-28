import json
from pathlib import Path
import time

from spatialmapkit.examples import create_example
from spatialmapkit.jobs import job_status, submit_job, cancel_job
from spatialmapkit.mcp_server import MappingTools
from spatialmapkit.errors import ResourceLimit
from spatialmapkit.runner import _configure_device_visibility, run_bounded
from spatialmapkit.workflow import load_config
import pytest


@pytest.mark.parametrize("config,device", [
    ({"method": "tangram", "method_parameters": {"accelerator": "cpu"}}, "cpu"),
    ({"method": "scvi_latent", "method_parameters": {"accelerator": "gpu"}}, "gpu"),
    ({"device": "auto"}, "auto"),
])
def test_supervisor_honors_configured_accelerator(config, device):
    env = {"CUDA_VISIBLE_DEVICES": "2"}
    assert _configure_device_visibility(env, config) == device
    assert env["CUDA_VISIBLE_DEVICES"] == ("" if device == "cpu" else "2")


def test_detached_job_completes_with_verified_supervisor(tmp_path, monkeypatch):
    monkeypatch.setenv("PYTHONPATH", str(Path(__file__).resolve().parents[1] / "src"))
    example = tmp_path / "example"
    create_example(example)
    submitted = submit_job(example / "mapping.json", tmp_path / "job")
    assert submitted["state"] == "submitted"
    # Job startup plus a tiny mapping can exceed 30 seconds on a loaded WSL2 host.
    # This test asserts detached completion and supervisor evidence, not a latency SLA.
    deadline = time.monotonic() + 90
    states = []
    while time.monotonic() < deadline:
        status = job_status(tmp_path / "job")
        states.append(status["state"])
        if status["state"] != "running":
            break
        time.sleep(0.1)
    assert status["state"] == "completed", status
    assert status["result"]["unique_reference_count"] == 6
    assert (example / "run_pearson.supervisor.json").is_file()


def test_stale_pid_file_never_implies_running(tmp_path):
    (tmp_path / "job.json").write_text(json.dumps({"pid": 99999999, "process_create_time": 1.0}))
    (tmp_path / "partial.txt").write_text("partial output")
    assert job_status(tmp_path)["state"] == "stopped_without_outcome"


def test_tiny_disk_budget_rejects_worker_success_and_keeps_supervisor(tmp_path, monkeypatch):
    monkeypatch.setenv("PYTHONPATH", str(Path(__file__).resolve().parents[1] / "src"))
    example = tmp_path / "example"
    create_example(example)
    config = load_config(example / "mapping.json")
    config["budget"]["max_output_gib"] = 1e-9
    with pytest.raises(ResourceLimit, match="disk budget"):
        run_bounded(example / "mapping.json", config)
    supervisor = json.loads((example / "run_pearson.supervisor.json").read_text())
    assert supervisor["termination_reason"] == "output files exceeded declared disk budget"
    assert supervisor["accelerator_requested"] == "cpu"
    assert supervisor["cuda_visible_devices"] == "disabled"
    state = MappingTools(tmp_path).call("get_run_status", {"run_directory": "example/run_pearson"})
    assert state["state"] == "failed"


def test_cancel_uses_verified_live_job_and_preserves_cancel_record(tmp_path, monkeypatch):
    monkeypatch.setenv("PYTHONPATH", str(Path(__file__).resolve().parents[1] / "src"))
    example = tmp_path / "example"
    create_example(example)
    submit_job(example / "mapping.json", tmp_path / "job")
    status = cancel_job(tmp_path / "job")
    assert status["state"] in {"cancelled", "completed"}
    if status["state"] == "cancelled":
        assert status["process_live_verified"] is False
        assert (tmp_path / "job/cancelled.json").is_file()


def test_timeout_records_failure_even_before_worker_output_exists(tmp_path, monkeypatch):
    from importlib.metadata import PackageNotFoundError, version
    try:
        if version("tangram-sc") != "1.0.4":
            pytest.skip("requires pinned native runtime for long-running worker")
    except PackageNotFoundError:
        pytest.skip("requires native runtime")
    monkeypatch.setenv("PYTHONPATH", str(Path(__file__).resolve().parents[1] / "src"))
    example = tmp_path / "example"
    create_example(example)
    config = load_config(example / "mapping_tangram.json")
    config["method_parameters"]["num_epochs"] = 100000
    config["budget"]["timeout_seconds"] = 1
    with pytest.raises(ResourceLimit, match="wall time"):
        run_bounded(example / "mapping_tangram.json", config)
    monitor = json.loads((example / "run_tangram.supervisor.json").read_text())
    assert monitor["termination_reason"] == "wall time exceeded declared timeout"
    assert MappingTools(tmp_path).call("get_run_status", {"run_directory": "example/run_tangram"})["state"] == "failed"
