import anndata as ad
import h5py
import numpy as np
import pandas as pd
import pytest
import json
from scipy import sparse

from spatialmapkit.errors import ContractError
from spatialmapkit.source_audit import audit_10x_import, audit_xenium_import


def test_original_count_audit_detects_numerical_corruption(tmp_path):
    expression = sparse.csc_matrix([[1, 2], [3, 4]], dtype=np.int32)
    source = tmp_path / "original.h5"
    with h5py.File(source, "w") as handle:
        handle.attrs["software_version"] = "test-export"
        matrix = handle.create_group("matrix")
        for name, value in (("data", expression.data), ("indices", expression.indices),
                            ("indptr", expression.indptr), ("shape", expression.shape)):
            matrix.create_dataset(name, data=value)
        matrix.create_dataset("barcodes", data=np.array([b"c1", b"c2"]))
        matrix.create_group("features").create_dataset("id", data=np.array([b"g1", b"g2"]))
    canonical = ad.AnnData(expression.T.tocsr(), obs=pd.DataFrame(index=["c1", "c2"]),
                          var=pd.DataFrame(index=["g1", "g2"]))
    target = tmp_path / "canonical.h5ad"
    canonical.write_h5ad(target)
    assert audit_10x_import(source, target)["exact_original_values"] is True
    canonical.X[0, 0] = 99
    canonical.write_h5ad(target)
    with pytest.raises(ContractError, match="values differ"):
        audit_10x_import(source, target)


def test_xenium_audit_checks_full_coordinates_and_rna_feature_coverage(tmp_path):
    original = sparse.csc_matrix([[1, 2], [3, 4], [5, 6]], dtype=np.int32)
    with h5py.File(tmp_path / "cell_feature_matrix.h5", "w") as handle:
        matrix = handle.create_group("matrix")
        for name, value in (("data", original.data), ("indices", original.indices),
                            ("indptr", original.indptr), ("shape", original.shape)):
            matrix.create_dataset(name, data=value)
        matrix.create_dataset("barcodes", data=np.array([b"c1", b"c2"]))
        features = matrix.create_group("features")
        features.create_dataset("id", data=np.array([b"g1", b"g2", b"negative_control"]))
        features.create_dataset("feature_type", data=np.array([b"Gene Expression", b"Gene Expression", b"Negative Control Codeword"]))
    metadata = pd.DataFrame({"cell_id": ["c1", "c2"], "x_centroid": [1., 2.], "y_centroid": [3., 4.]})
    metadata.to_parquet(tmp_path / "cells.parquet")
    (tmp_path / "experiment.xenium").write_text(json.dumps({"analysis_sw_version": "source-test", "pixel_size": 0.2125}))
    canonical = ad.AnnData(original[:2].T.tocsr(), obs=pd.DataFrame(index=["c1", "c2"]),
                          var=pd.DataFrame(index=["g1", "g2"]))
    canonical.obsm["spatial"] = metadata[["x_centroid", "y_centroid"]].to_numpy()
    target = tmp_path / "canonical.h5ad"
    canonical.write_h5ad(target)
    assert audit_xenium_import(tmp_path, target)["all_original_rna_features_preserved"] is True
    canonical.obsm["spatial"][1, 0] += 1
    canonical.write_h5ad(target)
    with pytest.raises(ContractError, match="coordinates"):
        audit_xenium_import(tmp_path, target)
    canonical.obsm["spatial"][1, 0] -= 1
    canonical[:, :1].write_h5ad(target)
    with pytest.raises(ContractError, match="coverage"):
        audit_xenium_import(tmp_path, target)
