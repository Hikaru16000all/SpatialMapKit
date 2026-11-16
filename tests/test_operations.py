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


def test_mcp_paired_assay_holdout_preflight_and_job(tmp_path, monkeypatch):
    import h5py
    from scipy import sparse

    monkeypatch.setenv("PYTHONPATH", str(Path(__file__).resolve().parents[1] / "src"))
    source = tmp_path / "source.h5"
    values = sparse.csc_matrix([[1, 2, 3, 4], [4.5, 0, 2.5, 1],
                                [3, 4, 5, 6], [0, 7.25, 1, 2]])
    with h5py.File(source, "w") as handle:
        matrix = handle.create_group("matrix")
        for name, array in (("data", values.data), ("indices", values.indices),
                            ("indptr", values.indptr), ("shape", values.shape)):
            matrix.create_dataset(name, data=array)
        matrix.create_dataset("barcodes", data=[b"c2", b"c1", b"c3", b"c4"])
        features = matrix.create_group("features")
        features.create_dataset("id", data=[b"g1", b"p1", b"g2", b"p2"])
        features.create_dataset("name", data=[b"G1", b"CD3E", b"G2", b"CD8A"])
        features.create_dataset("feature_type", data=[b"Gene Expression", b"Protein Expression",
                                                        b"Gene Expression", b"Protein Expression"])
    pd.DataFrame({"cell_id": ["c2", "c1", "c3", "c4"],
                  "x_centroid": [1., 2., 3., 4.], "y_centroid": [5., 6., 7., 8.]}).to_csv(
                      tmp_path / "cells.csv", index=False)
    config_path = tmp_path / "holdout.json"
    config_path.write_text(json.dumps({"schema_version": 1, "source": "source.h5",
        "output": "holdout", "dataset_id": "xenium_test", "cells_csv": "cells.csv",
        "test_fraction": 0.25, "seed": 3, "memory_gib": 2,
        "mapping_budget": {"memory_gib": 16, "disk_gib": 3, "timeout_seconds": 1800,
                           "max_output_gib": 9},
        "budget": {"memory_gib": 2, "disk_gib": 0.01, "threads": 1,
                   "timeout_seconds": 30, "max_output_gib": 1}}))
    api = MappingTools(tmp_path)
    missing_id = json.loads(config_path.read_text())
    missing_id.pop("dataset_id")
    (tmp_path / "missing_id.json").write_text(json.dumps(missing_id))
    with pytest.raises(ContractError, match="requires schema 1.*dataset_id"):
        api.call("inspect_operation", {"operation": "paired_assay_holdout_prepare",
                                        "config_path": "missing_id.json"})
    inspection = api.call("inspect_operation", {"operation": "paired_assay_holdout_prepare",
                                                  "config_path": "holdout.json"})
    assert inspection["status"] == "passed" and inspection["query_cells"] == 1
    api.call("submit_operation", {"operation": "paired_assay_holdout_prepare",
        "config_path": "holdout.json", "job_directory": "holdout_job", "execute": True})
    deadline = time.monotonic() + 30
    while time.monotonic() < deadline:
        status = api.call("get_job_status", {"job_directory": "holdout_job"})
        if status["state"] != "running":
            break
        time.sleep(0.1)
    assert status["state"] == "completed", status
    result = json.loads((tmp_path / "holdout/result.json").read_text())
    assert result["dataset_id"] == "xenium_test"
    assert result["spatial_coordinates_imported"] is True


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
    data = ad.AnnData(np.array([[1, 2], [3, 4]]), obs=pd.DataFrame(index=["a", "b"]),
                      var=pd.DataFrame(index=["x", "y"]))
    data.obsm["spatial"] = np.array([[1, 2], [3, 4]])
    data.write_h5ad(tmp_path / "input.h5ad")
    captured = {}

    def fake_run(path, config, *, worker_module="spatialmapkit.worker", inspection=None):
        captured.update(path=path, config=config, worker=worker_module, inspection=inspection)
        return {"status": "completed"}

    monkeypatch.setattr("spatialmapkit.runner.run_bounded", fake_run)
    result = run_operation(config_path, operation="platform_import")
    assert result == {"status": "completed"}
    assert captured["worker"] == "spatialmapkit.platform_worker"
    assert captured["inspection"]["platform"] == "generic_h5ad"
