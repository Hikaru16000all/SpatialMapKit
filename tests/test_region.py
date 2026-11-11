import anndata as ad
import numpy as np
import pandas as pd
import pytest

from spatialmapkit.errors import ContractError
from spatialmapkit.region import select_rectangle


def test_explicit_rectangle_includes_all_and_preserves_measurements(tmp_path):
    source = ad.AnnData(np.arange(8).reshape(4, 2), obs=pd.DataFrame(index=["a", "b", "c", "d"]))
    source.obsm["spatial"] = np.array([[0., 0.], [1., 1.], [2., 1.], [1., 2.]])
    source.uns["spatialmapkit_input"] = {"coordinate_system": "micron_frame"}
    source.write_h5ad(tmp_path / "source.h5ad")
    report = select_rectangle(tmp_path / "source.h5ad", tmp_path / "region", bounds=[0, 0, 2, 2],
                              coordinate_system="micron_frame", reason="declared region")
    selected = ad.read_h5ad(tmp_path / "region/spatial.h5ad")
    assert selected.obs_names.tolist() == ["a", "b"]
    np.testing.assert_array_equal(selected.X, source.X[:2])
    assert report["selected_cells"] == 2 and not report["full_slide"]
    with pytest.raises(ContractError, match="coordinate system"):
        select_rectangle(tmp_path / "source.h5ad", tmp_path / "other", bounds=[0, 0, 2, 2],
                         coordinate_system="wrong", reason="declared region")
