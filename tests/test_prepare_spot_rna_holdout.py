import json
import time

import anndata as ad
import numpy as np
import pandas as pd
import pytest
from scipy import sparse

from examples.benchmark.prepare_spot_rna_holdout import load_config, prepare
from spatialmapkit.errors import ContractError
from spatialmapkit.mcp_server import MappingTools
from spatialmapkit.operations import declared_paths, operation_api


def _fixture(tmp_path, capacity_source="same_section_registered_mxif_cell_count",
             reference_cell_type_column=None):
    spatial_path = tmp_path / "spatial.h5ad"
    reference_path = tmp_path / "reference.h5ad"
    capacity_path = tmp_path / "capacity.csv"
    spatial = ad.AnnData(sparse.csr_matrix([
        [1, 2, 3, 4, 5, 6], [2, 3, 4, 5, 6, 7], [3, 4, 5, 6, 7, 8],
    ]), obs=pd.DataFrame({"secret_truth": ["a", "b", "c"]}, index=["p1", "p2", "p3"]),
        var=pd.DataFrame(index=["g1", "g2", "g3", "g4", "g5", "g6"]),
        obsm={"spatial": np.asarray([[0., 0.], [1., 0.], [2., 0.]])})
    reference = ad.AnnData(sparse.csr_matrix([
        [1, 2, 3, 4, 5], [2, 3, 4, 5, 6], [3, 4, 5, 6, 7], [4, 5, 6, 7, 8],
    ]), obs=pd.DataFrame({"secret_cell_type": ["x", "y", "z", "w"]}, index=["r1", "r2", "r3", "r4"]),
        var=pd.DataFrame(index=["g1", "g2", "g3", "g4", "g5"]))
    spatial.write_h5ad(spatial_path)
    reference.write_h5ad(reference_path)
    pd.DataFrame({"dataset_id": ["study"] * 3, "slice_id": ["sample"] * 3,
        "split_id": ["registered"] * 3, "spot_id": ["p1", "p2", "p3"],
        "cell_count": [1, 0, 1], "capacity_source": [capacity_source] * 3,
        "mean_cell_numbers": [None] * 3, "pipeline_version": ["v1"] * 3}).to_csv(capacity_path, index=False)
    config_path = tmp_path / "prepare.json"
    config = {"schema_version": 1, "dataset_id": "study", "spatial": "spatial.h5ad",
        "reference": "reference.h5ad", "capacity_file": "capacity.csv", "capacity_dataset_id": "study",
        "capacity_slice_id": "sample", "capacity_split_id": "registered", "feature_seed": 7,
        "holdout_fraction": 0.4, "output": "prepared",
        "budget": {"memory_gib": 2, "disk_gib": 0.1, "threads": 1,
            "timeout_seconds": 60, "max_output_gib": 0.2}}
    if reference_cell_type_column is not None:
        config["reference_cell_type_column"] = reference_cell_type_column
    config_path.write_text(json.dumps(config))
    return config_path, spatial, reference


def test_spot_rna_holdout_freezes_disjoint_feature_axes_and_exact_values(tmp_path):
    config_path, spatial, reference = _fixture(tmp_path)
    manifest = prepare(load_config(config_path))
    matching = manifest["matching_features"]
    heldout = manifest["heldout_features"]
    assert set(matching).isdisjoint(heldout)
    assert set(matching) | set(heldout) == {"g1", "g2", "g3", "g4", "g5"}
    assert manifest["spatial_ids"] == ["p1", "p2", "p3"]
    assert manifest["reference_ids"] == ["r1", "r2", "r3", "r4"]
    assert manifest["capacities"] == [1, 0, 1]
    assert manifest["total_capacity"] == 2

    query = ad.read_h5ad(manifest["files"]["spatial"], backed="r")
    reference_train = ad.read_h5ad(manifest["files"]["reference"], backed="r")
    reference_held = ad.read_h5ad(manifest["files"]["paired_reference_rna"], backed="r")
    observed = ad.read_h5ad(manifest["files"]["evaluator_spatial_rna"], backed="r")
    try:
        assert query.obs_names.tolist() == spatial.obs_names.tolist()
        assert reference_train.obs_names.tolist() == reference.obs_names.tolist()
        assert reference_held.obs_names.tolist() == reference.obs_names.tolist()
        assert observed.obs_names.tolist() == spatial.obs_names.tolist()
        assert "secret_truth" not in query.obs and "secret_cell_type" not in reference_train.obs
        assert "secret_truth" not in observed.obs and "secret_cell_type" not in reference_held.obs
        assert query.var_names.astype(str).tolist() == matching
        assert reference_train.var_names.astype(str).tolist() == matching
        assert reference_held.var_names.astype(str).tolist() == heldout
        assert observed.var_names.astype(str).tolist() == heldout
        np.testing.assert_array_equal(query.X.to_memory().toarray(), spatial[:, matching].X.toarray())
        np.testing.assert_array_equal(reference_train.X.to_memory().toarray(), reference[:, matching].X.toarray())
        np.testing.assert_array_equal(reference_held.X.to_memory().toarray(), reference[:, heldout].X.toarray())
        np.testing.assert_array_equal(observed.X.to_memory().toarray(), spatial[:, heldout].X.toarray())
    finally:
        query.file.close()
        reference_train.file.close()
        reference_held.file.close()
        observed.file.close()


def test_spot_rna_holdout_rejects_reference_dependent_capacity_source(tmp_path):
    config_path, _, _ = _fixture(tmp_path, capacity_source="benchmark_truth")
    with pytest.raises(ContractError, match="non-truth provenance"):
        prepare(load_config(config_path))
    assert not (tmp_path / "prepared").exists()


def test_spot_rna_holdout_preserves_nonnegative_normalized_values(tmp_path):
    config_path, spatial, reference = _fixture(tmp_path)
    spatial.X = sparse.csr_matrix(spatial.X.toarray().astype(float) / 17.0)
    reference.X = sparse.csr_matrix(reference.X.toarray().astype(float) / 19.0)
    spatial.write_h5ad(tmp_path / "spatial.h5ad")
    reference.write_h5ad(tmp_path / "reference.h5ad")

    manifest = prepare(load_config(config_path))
    query = ad.read_h5ad(manifest["files"]["spatial"], backed="r")
    reference_train = ad.read_h5ad(manifest["files"]["reference"], backed="r")
    try:
        assert query.X.to_memory().data.dtype.kind == "f"
        assert reference_train.X.to_memory().data.dtype.kind == "f"
        np.testing.assert_array_equal(query.X.to_memory().toarray(),
                                      spatial[:, manifest["matching_features"]].X.toarray())
        np.testing.assert_array_equal(reference_train.X.to_memory().toarray(),
                                      reference[:, manifest["matching_features"]].X.toarray())
    finally:
        query.file.close()
        reference_train.file.close()


def test_spot_rna_holdout_preserves_only_declared_reference_cell_type(tmp_path):
    config_path, _, reference = _fixture(tmp_path, reference_cell_type_column="secret_cell_type")
    manifest = prepare(load_config(config_path))
    assert manifest["reference_cell_type_column"] == "secret_cell_type"

    for key in ("reference", "paired_reference_rna"):
        source = ad.read_h5ad(manifest["files"][key], backed="r")
        try:
            assert source.obs["secret_cell_type"].astype(str).tolist() == reference.obs["secret_cell_type"].tolist()
        finally:
            source.file.close()
    query = ad.read_h5ad(manifest["files"]["spatial"], backed="r")
    try:
        assert "secret_cell_type" not in query.obs
    finally:
        query.file.close()


def test_spot_rna_holdout_is_registered_for_cli_python_and_mcp(tmp_path):
    config_path, _, _ = _fixture(tmp_path)
    loader, inspector, worker = operation_api("spot_rna_holdout_prepare")
    config = loader(config_path)
    assert worker == "spatialmapkit.spot_rna_holdout_worker"
    assert inspector(config)["operation"] == "spot_rna_holdout_prepare"
    assert set(declared_paths("spot_rna_holdout_prepare", config)) == {
        config["spatial"], config["reference"], config["capacity_file"], config["output"]}
    mcp = MappingTools(tmp_path)
    report = mcp.call("inspect_operation", {"config_path": config_path.name,
        "operation": "spot_rna_holdout_prepare"})
    assert report["operation"] == "spot_rna_holdout_prepare"
    submitted = mcp.call("submit_operation", {"config_path": config_path.name,
        "operation": "spot_rna_holdout_prepare", "job_directory": "prepare_job", "execute": True})
    assert submitted["state"] == "submitted"
    deadline = time.monotonic() + 30
    while time.monotonic() < deadline:
        status = mcp.call("get_job_status", {"job_directory": "prepare_job"})
        if status.get("state") != "running":
            break
        time.sleep(0.1)
    assert status["state"] == "completed", status
    assert (tmp_path / "prepared/manifest.json").is_file()
