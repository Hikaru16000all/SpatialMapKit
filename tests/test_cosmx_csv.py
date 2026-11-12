import json

import anndata as ad
import numpy as np
import pandas as pd
import pytest

from spatialmapkit.errors import ContractError
from spatialmapkit.cosmx_csv import audit_cosmx_csv
from spatialmapkit.platforms import execute_import, load_import_config


def make_source(tmp_path):
    source = tmp_path / "source"
    source.mkdir()
    expression = pd.DataFrame({
        "fov": [1, 1, 2], "cell_ID": [10, 11, 10],
        "GENE_A": [2, 0, 7], "GENE_B": [0, 3, 1],
    })
    metadata = pd.DataFrame({
        "fov": [1, 1], "cell_ID": [10, 11],
        "CenterX_global_px": [100.25, 110.5], "CenterY_global_px": [200.5, 210.75],
        "Area": [18.0, 22.0],
    })
    expression.to_csv(source / "exprMat_file.csv.gz", index=False, compression="gzip")
    metadata.to_csv(source / "metadata_file.csv.gz", index=False, compression="gzip")
    config = {
        "schema_version": 1, "platform": "cosmx", "source": "source", "output": "imported",
        "dataset_id": "F1_6", "export_version": "source_version_unreported", "spatial_unit": "cell",
        "coordinate_unit": "pixel", "coordinate_system": "global_centroid_pixels",
        "estimated_memory_gib": 0.1, "save_spatialdata": False,
        "reader_options": {"cell_table_only": True, "unmatched_policy": "exclude"},
        "budget": {"memory_gib": 2, "disk_gib": 0.001, "threads": 1, "timeout_seconds": 120},
    }
    path = tmp_path / "import.json"
    path.write_text(json.dumps(config))
    return path, expression, metadata


def test_cosmx_cell_table_import_and_source_audit_preserve_counts_ids_and_global_coordinates(tmp_path):
    config_path, _, _ = make_source(tmp_path)
    config = load_import_config(config_path)
    report = execute_import(config)
    result = ad.read_h5ad(tmp_path / "imported" / "spatial.h5ad")
    assert report["status"] == "completed"
    assert report["spatialdata_saved"] is False
    assert report["source_adapter"]["expression_only_ids"] == ["2_10"]
    assert result.obs_names.tolist() == ["F1_6:1_10", "F1_6:1_11"]
    assert result.var_names.tolist() == ["GENE_A", "GENE_B"]
    np.testing.assert_array_equal(result.X.toarray(), [[2, 0], [0, 3]])
    np.testing.assert_array_equal(result.obsm["spatial"], [[100.25, 200.5], [110.5, 210.75]])
    assert result.obs["Area"].tolist() == [18.0, 22.0]
    assert result.uns["spatialmapkit_input"]["reader_version"] == "spatialmapkit_cosmx_cell_csv_v1"
    assert "no images, cell masks or polygon boundaries" in result.uns["spatialmapkit_cosmx_csv"]["geometry_scope"]
    audit = audit_cosmx_csv(config, tmp_path / "imported" / "spatial.h5ad", memory_mib=512)
    assert audit["status"] == "passed"
    assert audit["exact_counts"] is True
    assert audit["exact_global_centroids"] is True
    assert audit["excluded_expression_ids"] == 1


def test_cosmx_unmatched_cells_fail_unless_exclusion_is_explicit(tmp_path):
    config_path, _, _ = make_source(tmp_path)
    config = json.loads(config_path.read_text())
    config["reader_options"].pop("unmatched_policy")
    config_path.write_text(json.dumps(config))
    with pytest.raises(ContractError, match="unmatched IDs"):
        execute_import(load_import_config(config_path))


def test_cosmx_source_audit_rejects_changed_imported_count(tmp_path):
    config_path, _, _ = make_source(tmp_path)
    config = load_import_config(config_path)
    execute_import(config)
    imported_path = tmp_path / "imported" / "spatial.h5ad"
    result = ad.read_h5ad(imported_path)
    result.X[0, 0] += 1
    result.write_h5ad(imported_path)
    with pytest.raises(ContractError, match="counts differ"):
        audit_cosmx_csv(config, imported_path, memory_mib=512)


def test_cosmx_table_only_rejects_spatialdata_claim_and_path_escape(tmp_path):
    config_path, _, _ = make_source(tmp_path)
    config = json.loads(config_path.read_text())
    config["save_spatialdata"] = True
    config_path.write_text(json.dumps(config))
    with pytest.raises(ContractError, match="cannot claim/save"):
        load_import_config(config_path)
    config["save_spatialdata"] = False
    config["reader_options"]["expression_file"] = "../outside.csv.gz"
    config_path.write_text(json.dumps(config))
    loaded = load_import_config(config_path)
    with pytest.raises(ContractError, match="stay inside"):
        from spatialmapkit.cosmx_csv import read_cosmx_cell_table
        read_cosmx_cell_table(loaded)
