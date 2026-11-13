import anndata as ad
import numpy as np
import pandas as pd
import pytest

from spatialmapkit.errors import ContractError
from spatialmapkit.merscope_audit import audit_merscope_cell_tables


def test_merscope_audit_checks_counts_blanks_ids_and_coordinates(tmp_path):
    pd.DataFrame({"cell": ["100000000000000001", "100000000000000002"],
                  "gene": [1, 2], "Blank-1": [3, 4]}).to_csv(tmp_path / "cell_by_gene.csv", index=False)
    metadata = pd.DataFrame({"EntityID": ["100000000000000001", "100000000000000002"],
                             "center_x": [1., 2.], "center_y": [3., 4.]})
    metadata.to_csv(tmp_path / "cell_metadata.csv", index=False)
    data = ad.AnnData(np.array([[1], [2]]), obs=pd.DataFrame(index=metadata.EntityID),
                      var=pd.DataFrame(index=["gene"]))
    data.obsm["spatial"] = metadata[["center_x", "center_y"]].to_numpy()
    data.obsm["blank"] = pd.DataFrame({"Blank-1": [3, 4]}, index=data.obs_names)
    path = tmp_path / "spatial.h5ad"
    data.write_h5ad(path)
    assert audit_merscope_cell_tables(tmp_path, path, block_rows=1)["blank_probes"] == 1
    metadata.loc[0, "center_x"] = 9
    metadata.to_csv(tmp_path / "cell_metadata.csv", index=False)
    with pytest.raises(ContractError, match="centroids differ"):
        audit_merscope_cell_tables(tmp_path, path, block_rows=1)


@pytest.mark.parametrize("column,expected", [("gene", "gene counts"), ("Blank-1", "blank probe counts"),
                                              ("cell", "cell IDs")])
def test_merscope_audit_rejects_changed_source_rows(tmp_path, column, expected):
    counts = pd.DataFrame({"cell": ["123456789012345678"], "gene": [2], "Blank-1": [4]})
    metadata = pd.DataFrame({"EntityID": ["123456789012345678"], "center_x": [1.], "center_y": [2.]})
    metadata.to_csv(tmp_path / "cell_metadata.csv", index=False)
    data = ad.AnnData(np.array([[2]]), obs=pd.DataFrame(index=metadata.EntityID), var=pd.DataFrame(index=["gene"]))
    data.obsm["spatial"] = np.array([[1., 2.]])
    data.obsm["blank"] = pd.DataFrame({"Blank-1": [4]}, index=data.obs_names)
    path = tmp_path / "spatial.h5ad"
    data.write_h5ad(path)
    counts.loc[0, column] = "123456789012345679" if column == "cell" else 5
    counts.to_csv(tmp_path / "cell_by_gene.csv", index=False)
    with pytest.raises(ContractError, match=expected):
        audit_merscope_cell_tables(tmp_path, path, block_rows=1)
