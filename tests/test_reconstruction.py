from importlib.metadata import PackageNotFoundError, version
import json

import anndata as ad
import numpy as np
import pandas as pd
import pytest
from scipy import sparse

from spatialmapkit.errors import ContractError
from spatialmapkit.reconstruction import inspect_reconstruction, load_reconstruction_config, reconstruct_bins


def native_ready():
    try:
        if version("bin2cell") != "0.3.5":
            pytest.skip("pinned Bin2cell runtime not installed")
    except PackageNotFoundError:
        pytest.skip("pinned Bin2cell runtime not installed")


def make_bins():
    data = ad.AnnData(sparse.csr_matrix([[1, 2], [3, 4], [5, 6], [7, 8], [9, 10]]),
        obs=pd.DataFrame({"array_row": [0, 0, 1, 1, 2], "array_col": [0, 1, 0, 1, 0],
                          "labels": [1, 1, 2, 2, 0]}, index=[f"bin{i}" for i in range(5)]),
        var=pd.DataFrame(index=["g1", "g2"]))
    data.obsm["spatial"] = data.obs[["array_col", "array_row"]].to_numpy() * 4
    return data


def config():
    return {"source_platform": "visium_hd", "bin_size_um": 2, "dataset_id": "sample",
            "pixel_size_um": 0.5, "labels_source": "synthetic membership example", "labels_column": "labels"}


def test_native_bin2cell_sums_membership_and_keeps_background():
    native_ready()
    bins = make_bins()
    cells, membership, qc = reconstruct_bins(bins, config())
    np.testing.assert_array_equal(cells.X.toarray(), [[4, 6], [12, 14]])
    np.testing.assert_array_equal(cells.layers["raw_bin_counts"].toarray(), [[4, 6], [12, 14]])
    np.testing.assert_array_equal(cells.obsm["spatial"], [[2, 0], [2, 4]])
    assert qc["assigned_bins"] == 4 and qc["unassigned_bins"] == 1
    assert membership.iloc[4]["cell_id"] == ""
    assert cells.uns["spatialmapkit_input"]["ground_truth_cell_boundaries"] is False
    np.testing.assert_array_equal(bins.X.toarray(), [[1, 2], [3, 4], [5, 6], [7, 8], [9, 10]])


def test_reconstruction_rejects_wrong_platform_before_native_import(tmp_path):
    data = dict(config(), schema_version=1, source="bins.h5ad", output="cells", source_platform="stereoseq")
    path = tmp_path / "config.json"
    path.write_text(json.dumps(data))
    with pytest.raises(ContractError, match="only accepts"):
        load_reconstruction_config(path)


def test_sparse_preflight_uses_stored_entries_and_reserves_per_bin_metadata(tmp_path, monkeypatch):
    source = tmp_path / "sparse-bins.h5ad"
    matrix = sparse.csr_matrix((np.ones(32_000, dtype=np.int32),
        (np.arange(32_000) % 330_000, np.arange(32_000) % 32_285)), shape=(330_000, 32_285))
    bins = ad.AnnData(matrix, obs=pd.DataFrame(index=[f"bin{i}" for i in range(matrix.shape[0])]),
        var=pd.DataFrame(index=[f"gene{i}" for i in range(matrix.shape[1])]))
    bins.write_h5ad(source)
    config_path = tmp_path / "reconstruction.json"
    config_path.write_text(json.dumps({"schema_version": 1, "source": "sparse-bins.h5ad", "output": "cells",
        "dataset_id": "sparse-test", "source_platform": "visium_hd", "bin_size_um": 2,
        "pixel_size_um": 1.0, "labels_source": "test labels", "labels_column": "labels",
        "budget": {"memory_gib": 4, "disk_gib": 0.1, "threads": 1, "timeout_seconds": 60,
                    "max_output_gib": 1}}))
    monkeypatch.setattr("spatialmapkit.reconstruction.version", lambda _: "0.3.5")
    inspection = inspect_reconstruction(load_reconstruction_config(config_path))
    assert inspection["bins"] == 330_000 and inspection["features"] == 32_285
    assert inspection["estimated_working_bytes"] < 4 * 1024**3
    assert inspection["estimated_working_bytes"] >= 330_000 * 2048


def test_sparse_image_labels_follow_native_pixel_axis_order(tmp_path):
    native_ready()
    bins = make_bins()
    label_image = sparse.lil_matrix((10, 10), dtype=np.int32)
    label_image[0, 0] = 1
    label_image[0, 4] = 1
    label_image[4, 0] = 2
    label_image[4, 4] = 2
    path = tmp_path / "mask.npz"
    sparse.save_npz(path, label_image.tocsr())
    parameters = config()
    del parameters["labels_column"]
    parameters["labels_npz"] = str(path)
    cells, membership, qc = reconstruct_bins(bins, parameters)
    np.testing.assert_array_equal(cells.X.toarray(), [[4, 6], [12, 14]])
    assert qc["bins_outside_mask"] == 0
