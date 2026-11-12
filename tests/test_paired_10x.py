import h5py
import numpy as np
import pytest
from scipy import sparse

from spatialmapkit.errors import ContractError, ResourceLimit
from spatialmapkit.paired_10x import read_paired_10x, prepare_assay_control
from spatialmapkit.data import import_10x_reference


def test_original_feature_types_and_barcodes_preserve_paired_values(tmp_path):
    path = tmp_path / "source.h5"
    values = sparse.csc_matrix([[1, 2], [9, 8], [3, 4]], dtype=np.int32)
    with h5py.File(path, "w") as handle:
        matrix = handle.create_group("matrix")
        for name, array in (("data", values.data), ("indices", values.indices), ("indptr", values.indptr), ("shape", values.shape)):
            matrix.create_dataset(name, data=array)
        matrix.create_dataset("barcodes", data=[b"c2", b"c1"])
        features = matrix.create_group("features")
        features.create_dataset("id", data=[b"g1", b"p1", b"g2"])
        features.create_dataset("name", data=[b"G1", b"CD1", b"G2"])
        features.create_dataset("feature_type", data=[b"Gene Expression", b"Antibody Capture", b"Gene Expression"])
    assays, info = read_paired_10x(path)
    assert assays["rna"].obs_names.tolist() == assays["protein"].obs_names.tolist() == ["c2", "c1"]
    np.testing.assert_array_equal(assays["rna"].X.toarray(), [[1, 3], [2, 4]])
    np.testing.assert_array_equal(assays["protein"].X.toarray(), [[9], [8]])
    assert info["rna_features"] == 2 and info["protein_features"] == 1
    imported = import_10x_reference(path, tmp_path / "reference")
    assert imported["cells"] == 2 and imported["excluded_non_gene_features"] == 1
    import anndata as ad
    np.testing.assert_array_equal(ad.read_h5ad(tmp_path / "reference/reference_rna.h5ad").X.toarray(), [[1, 3], [2, 4]])
    cells = tmp_path / "cells.csv.gz"
    import pandas as pd
    pd.DataFrame({"cell_id": ["c2", "c1"], "x_centroid": [10., 20.], "y_centroid": [30., 40.]}).to_csv(cells, index=False, compression="gzip")
    spatial_import = import_10x_reference(path, tmp_path / "spatial_reference", cells_csv=cells)
    assert spatial_import["coordinates_imported"] is True
    spatial_data = ad.read_h5ad(tmp_path / "spatial_reference/reference_rna.h5ad")
    np.testing.assert_array_equal(spatial_data.obsm["spatial"], [[10., 30.], [20., 40.]])
    assert spatial_data.obs_names.tolist() == ["c2", "c1"]
    report = prepare_assay_control(path, tmp_path / "control", query_cells=1)
    assert report["query_in_reference"] and report["complete_original_count_and_axis_roundtrip"]
    np.testing.assert_array_equal(ad.read_h5ad(tmp_path / "control/evaluator/observed_protein.h5ad").X.toarray(), [[9]])
    with pytest.raises(ResourceLimit):
        read_paired_10x(path, memory_gib=0.01)
    with h5py.File(path, "r+") as handle:
        handle["matrix/barcodes"][1] = b"c2"
    with pytest.raises(ContractError, match="duplicate"):
        read_paired_10x(path)
