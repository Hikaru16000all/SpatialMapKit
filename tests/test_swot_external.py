import json
from pathlib import Path
from types import SimpleNamespace

import anndata as ad
import numpy as np
import pandas as pd
import pytest

from examples.method_plugin import run_swot_score_graph as swot

from examples.method_plugin.run_swot_score_graph import (
    estimate_peak_working_bytes,
    git_identity,
    read_inputs,
    validate_expected_axes,
)


def _write_inputs(tmp_path, annotation_ids=("cell-b", "cell-a")):
    spatial = ad.AnnData(
        X=np.array([[1, 2], [2, 1]], dtype=np.float32),
        obs=pd.DataFrame(index=["spot-1", "spot-2"]),
        var=pd.DataFrame(index=["gene-1", "gene-2"]),
    )
    spatial.obsm["spatial"] = np.array([[0.0, 0.0], [1.0, 1.0]])
    reference = ad.AnnData(
        X=np.array([[2, 1], [1, 2]], dtype=np.float32),
        obs=pd.DataFrame(index=["cell-a", "cell-b"]),
        var=pd.DataFrame(index=["gene-1", "gene-2"]),
    )
    annotations = ad.AnnData(
        X=np.zeros((len(annotation_ids), 1), dtype=np.float32),
        obs=pd.DataFrame({"CellType": [f"type-{cell[-1]}" for cell in annotation_ids]},
                         index=list(annotation_ids)),
        var=pd.DataFrame(index=["unused"]),
    )
    spatial_path, reference_path, annotation_path = (
        tmp_path / "spatial.h5ad", tmp_path / "reference.h5ad", tmp_path / "annotations.h5ad"
    )
    spatial.write_h5ad(spatial_path)
    reference.write_h5ad(reference_path)
    annotations.write_h5ad(annotation_path)
    return spatial_path, reference_path, annotation_path


def test_swot_annotation_h5ad_is_aligned_by_exact_reference_ids(tmp_path):
    spatial, reference, annotations = _write_inputs(tmp_path)

    _, aligned, _, _, preflight = read_inputs(spatial, reference, annotations)
    try:
        assert aligned.isbacked
        assert aligned.obs["cell_types"].tolist() == ["type-a", "type-b"]
        assert preflight["reference_celltype_count"] == 2
        assert set(preflight["peak_estimate_by_phase_bytes"]) == {
            "cell_distance_build", "cross_distance_build", "spatial_cost_build",
            "structured_transport",
        }
    finally:
        aligned.file.close()


def test_swot_annotation_h5ad_rejects_a_different_reference_axis(tmp_path):
    spatial, reference, annotations = _write_inputs(tmp_path, ("cell-a", "cell-c"))

    with pytest.raises(ValueError, match="exactly match the complete reference axis"):
        _, aligned, _, _, _ = read_inputs(spatial, reference, annotations)
        aligned.file.close()


def test_swot_resource_estimate_scales_with_dense_reference_axis():
    small, _ = estimate_peak_working_bytes(10, 100_000, 1)
    large, _ = estimate_peak_working_bytes(10, 200_000, 1)

    assert large > 3 * small


def test_swot_manifest_accepts_the_commit_of_an_immutable_snapshot():
    commit = "a" * 40

    assert git_identity(commit) == (commit, False)
    with pytest.raises(ValueError, match="full lowercase Git commit ID"):
        git_identity("not-a-commit")


def test_swot_preflight_rejects_changes_to_frozen_axis_sizes():
    preflight = {"spatial_units": 1991, "reference_cells": 73260, "shared_features": 7768}

    validate_expected_axes(preflight, {
        "spatial_units": 1991,
        "reference_cells": 73260,
        "shared_features": 7768,
    })
    with pytest.raises(ValueError, match="frozen input axis sizes changed"):
        validate_expected_axes(preflight, {"shared_features": 9814})


def _supervisor_config(tmp_path):
    return {
        "output": str(tmp_path / "producer"),
        "memory_gib": 160,
        "disk_gib": 1,
        "threads": 8,
        "timeout_seconds": 86400,
        "max_output_gib": 128,
        "spatial": str(tmp_path / "spatial.h5ad"),
        "reference": str(tmp_path / "reference.h5ad"),
        "annotation_h5ad": str(tmp_path / "annotations.h5ad"),
        "annotation_column": "CellType",
        "adapter_source_commit": "a" * 40,
        "expected_spatial_units": 2,
        "expected_reference_cells": 2,
        "expected_shared_features": 2,
    }


def test_swot_supervisor_refuses_duplicate_submission_artifacts(tmp_path):
    config = _supervisor_config(tmp_path)
    config_path = tmp_path / "config.json"
    config_path.write_text(json.dumps(config), encoding="utf-8")
    Path(config["output"]).with_name("producer.worker.log").touch()

    with pytest.raises(FileExistsError, match="refusing duplicate submission"):
        swot.supervise(config_path)


def test_swot_supervisor_records_failure_when_worker_exceeds_memory(tmp_path, monkeypatch):
    config = _supervisor_config(tmp_path)
    config_path = tmp_path / "config.json"
    config_path.write_text(json.dumps(config), encoding="utf-8")
    process_state = SimpleNamespace(killed=False)

    class FakeProcess:
        pid = 12345

        def poll(self):
            return None

        def wait(self):
            return -9

    class FakePsutilProcess:
        def __init__(self, pid=None):
            self.affinity = list(range(16))

        def cpu_affinity(self, cpus=None):
            if cpus is not None:
                self.affinity = list(cpus)
            return list(self.affinity)

        def children(self, recursive=False):
            return []

        def memory_info(self):
            return SimpleNamespace(rss=161 * 1024**3)

        def kill(self):
            process_state.killed = True

    monkeypatch.setattr(swot.psutil, "Process", FakePsutilProcess)
    monkeypatch.setattr(swot.psutil, "virtual_memory",
                        lambda: SimpleNamespace(available=400 * 1024**3))
    monkeypatch.setattr(swot.shutil, "disk_usage",
                        lambda path: SimpleNamespace(free=2 * 1024**3))
    monkeypatch.setattr(swot.subprocess, "Popen", lambda *args, **kwargs: FakeProcess())

    with pytest.raises(RuntimeError, match="process-tree RSS exceeded declared memory budget"):
        swot.supervise(config_path)

    output = Path(config["output"])
    failure = json.loads(output.with_name("producer.failure.json").read_text(encoding="utf-8"))
    supervisor = json.loads(output.with_name("producer.supervisor.json").read_text(encoding="utf-8"))
    assert process_state.killed
    assert failure["status"] == "failed"
    assert failure["reason"] == "process-tree RSS exceeded declared memory budget"
    assert supervisor["sampled_peak_tree_rss_bytes"] > 160 * 1024**3
