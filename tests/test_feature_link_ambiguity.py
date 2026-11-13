import anndata as ad
import numpy as np
import pandas as pd
import pytest
from scipy import sparse

from spatialmapkit.errors import ContractError
from spatialmapkit.feature_link import prepare_feature_linked_h5ad


def test_ambiguous_links_require_explicit_exclusion(tmp_path):
    source = ad.AnnData(sparse.csr_matrix([[1, 2, 3, 4]]),
                        obs=pd.DataFrame(index=["cell"]),
                        var=pd.DataFrame({"symbol": ["A", "A", "B", "C"]}, index=["id1", "id2", "id3", "id4"]))
    reference = ad.AnnData(sparse.csr_matrix([[1, 1, 1]]),
                           obs=pd.DataFrame(index=["ref"]), var=pd.DataFrame(index=["A", "B", "C"]))
    source.write_h5ad(tmp_path / "source.h5ad")
    reference.write_h5ad(tmp_path / "reference.h5ad")
    args = (tmp_path / "source.h5ad", tmp_path / "reference.h5ad")
    with pytest.raises(ContractError, match="duplicated"):
        prepare_feature_linked_h5ad(*args, tmp_path / "rejected", source_feature_column="symbol")
    report = prepare_feature_linked_h5ad(*args, tmp_path / "accepted", source_feature_column="symbol",
                                         exclude_ambiguous_features=True)
    result = ad.read_h5ad(tmp_path / "accepted/spatial.h5ad")
    assert list(result.var_names) == ["B", "C"]
    np.testing.assert_array_equal(result.X.toarray(), [[3, 4]])
    assert list(result.uns["spatialmapkit_feature_link"]["ambiguous_source_feature_ids"]) == ["id1", "id2"]
    assert report["ambiguous_features_excluded"] == 2
