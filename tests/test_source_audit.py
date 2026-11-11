import anndata as ad
import h5py
import numpy as np
import pandas as pd
import pytest
from scipy import sparse

from spatialmapkit.errors import ContractError
from spatialmapkit.source_audit import audit_10x_import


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
