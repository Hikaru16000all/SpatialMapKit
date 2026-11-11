import json

import anndata as ad
import numpy as np
import pandas as pd
import pytest

from spatialmapkit.errors import ContractError
from spatialmapkit.platforms import canonical_table, execute_import, load_import_config


def config_for(tmp_path, **updates):
    config = {"schema_version": 1, "platform": "generic_h5ad", "source": "input.h5ad", "output": "imported",
        "dataset_id": "example", "export_version": "user-export-1", "spatial_unit": "cell",
        "coordinate_unit": "micrometer", "coordinate_system": "slide", "estimated_memory_gib": 0.01,
        "budget": {"memory_gib": 2, "disk_gib": 0.001}}
    config.update(updates)
    path = tmp_path / "import.json"
    path.write_text(json.dumps(config))
    return path


def table():
    data = ad.AnnData(np.array([[1, 2], [3, 4]], dtype=float), obs=pd.DataFrame(index=["c1", "c2"]),
        var=pd.DataFrame({"gene_ids": ["ENSG1", "ENSG2"]}, index=["A", "A-1"]))
    data.obsm["spatial"] = np.array([[1, 2], [3, 4]], dtype=float)
    return data


def test_generic_import_preserves_values_stable_ids_and_units(tmp_path):
    source = table()
    source.write_h5ad(tmp_path / "input.h5ad")
    report = execute_import(load_import_config(config_for(tmp_path)))
    result = ad.read_h5ad(tmp_path / "imported/spatial.h5ad")
    assert result.var_names.tolist() == ["ENSG1", "ENSG2"]
    np.testing.assert_array_equal(result.X, source.X)
    assert result.uns["spatialmapkit_input"]["coordinate_unit"] == "micrometer"
    assert report["coordinate_calibration_verified"] is False


def test_cosmx_uses_global_coordinates_and_refuses_missing_global(tmp_path):
    config = load_import_config(config_for(tmp_path, platform="cosmx"))
    source = table()
    with pytest.raises(ContractError, match="global"):
        canonical_table(source, config)
    source.obsm["global"] = np.array([[100, 200], [300, 400]])
    canonical = canonical_table(source, config)
    np.testing.assert_array_equal(canonical.obsm["spatial"], source.obsm["global"])
    np.testing.assert_array_equal(source.obsm["spatial"], [[1, 2], [3, 4]])


def test_ambiguous_feature_identity_and_bad_geometry_fail(tmp_path):
    config = load_import_config(config_for(tmp_path))
    source = table()
    source.var["gene_ids"] = ["same", "same"]
    with pytest.raises(ContractError, match="duplicate"):
        canonical_table(source, config)
    source = table()
    source.obsm["spatial"][0, 0] = np.nan
    with pytest.raises(ContractError, match="coordinates"):
        canonical_table(source, config)


def test_native_spatial_unit_cannot_be_mislabeled(tmp_path):
    with pytest.raises(ContractError, match="spatial unit"):
        load_import_config(config_for(tmp_path, platform="visium", spatial_unit="cell"))
    with pytest.raises(ContractError, match="HD spatial_unit"):
        load_import_config(config_for(tmp_path, platform="visium_hd", spatial_unit="cell"))
