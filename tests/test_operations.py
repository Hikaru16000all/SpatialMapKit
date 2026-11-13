import json
from pathlib import Path
import time

import anndata as ad
import numpy as np
import pandas as pd
import pytest

from spatialmapkit.errors import ContractError
from spatialmapkit.api import run_operation
from spatialmapkit.mcp_server import MappingTools
from spatialmapkit.operations import operation_api


def import_case(root, source="input.h5ad"):
    path = root / "import.json"
    path.write_text(json.dumps({"schema_version": 1, "platform": "generic_h5ad", "source": source, "output": "imported",
        "dataset_id": "example", "export_version": "v1", "spatial_unit": "cell", "coordinate_unit": "pixel",
        "coordinate_system": "image", "estimated_memory_gib": 0.01, "budget": {"memory_gib": 2, "disk_gib": 0.001, "timeout_seconds": 30}}))
    return path


def test_mcp_platform_job_and_live_outcome(tmp_path, monkeypatch):
    monkeypatch.setenv("PYTHONPATH", str(Path(__file__).resolve().parents[1] / "src"))
    data = ad.AnnData(np.array([[1, 2], [3, 4]]), obs=pd.DataFrame(index=["a", "b"]), var=pd.DataFrame(index=["x", "y"]))
    data.obsm["spatial"] = np.array([[1, 2], [3, 4]])
    data.write_h5ad(tmp_path / "input.h5ad")
    import_case(tmp_path)
    api = MappingTools(tmp_path)
    assert api.call("inspect_operation", {"operation": "platform_import", "config_path": "import.json"})["platform"] == "generic_h5ad"
    api.call("submit_operation", {"operation": "platform_import", "config_path": "import.json", "job_directory": "job", "execute": True})
    deadline = time.monotonic() + 30
    while time.monotonic() < deadline:
        status = api.call("get_job_status", {"job_directory": "job"})
        if status["state"] != "running":
            break
        time.sleep(0.1)
    assert status["state"] == "completed", status
    assert status["result"]["operation"] == "platform_import"


def test_mcp_sync_operation_uses_registered_worker(tmp_path, monkeypatch):
    data = ad.AnnData(np.array([[1, 2], [3, 4]]), obs=pd.DataFrame(index=["a", "b"]),
                      var=pd.DataFrame(index=["x", "y"]))
    data.obsm["spatial"] = np.array([[1, 2], [3, 4]])
    data.write_h5ad(tmp_path / "input.h5ad")
    import_case(tmp_path)
    captured = {}

    def fake_run(path, config, *, worker_module="spatialmapkit.worker", inspection=None):
        captured.update(worker=worker_module, inspection=inspection)
        return {"status": "completed"}

    monkeypatch.setattr("spatialmapkit.runner.run_bounded", fake_run)
    result = MappingTools(tmp_path).call("run_mapping", {"config_path": "import.json", "execute": True})
    assert result == {"status": "completed"}
    assert captured["worker"] == "spatialmapkit.platform_worker"
    assert captured["inspection"]["platform"] == "generic_h5ad"


def test_mcp_native_override_paths_and_unknown_workers_cannot_escape(tmp_path):
    path = import_case(tmp_path)
    config = json.loads(path.read_text())
    config.update(platform="visium", spatial_unit="spot", reader_options={"counts_file": "../../outside.h5"})
    path.write_text(json.dumps(config))
    with pytest.raises(ContractError, match="escapes"):
        MappingTools(tmp_path).call("inspect_operation", {"operation": "platform_import", "config_path": "import.json"})
    with pytest.raises(ContractError, match="unknown"):
        operation_api("arbitrary_module")


def test_python_operation_api_uses_registered_worker_and_inspection(tmp_path, monkeypatch):
    config_path = import_case(tmp_path)
    captured = {}

    def fake_run(path, config, *, worker_module="spatialmapkit.worker", inspection=None):
        captured.update(path=path, config=config, worker=worker_module, inspection=inspection)
        return {"status": "completed"}

    monkeypatch.setattr("spatialmapkit.runner.run_bounded", fake_run)
    result = run_operation(config_path, operation="platform_import")
    assert result == {"status": "completed"}
    assert captured["worker"] == "spatialmapkit.platform_worker"
    assert captured["inspection"]["platform"] == "generic_h5ad"
