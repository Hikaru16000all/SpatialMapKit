import json

import anndata as ad
import numpy as np
import pandas as pd
import pytest

from spatialmapkit.errors import ContractError
from spatialmapkit.platforms import (canonical_table, execute_import, load_import_config,
    link_xenium_boundaries, inspect_import, inspect_stereoseq_cellbin_gef, inspect_stereoseq_layout,
    validate_stereoseq_axes)
from spatialmapkit.source_audit import audit_h5ad_import
from spatialmapkit.merscope_csv import audit_merscope_csv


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


def test_merscope_table_only_import_reorders_metadata_and_audits_source(tmp_path):
    source_dir = tmp_path / "merscope"
    source_dir.mkdir()
    pd.DataFrame({"cell": ["c2", "c1"], "GeneA": [4, 1], "GeneB": [0, 2]}).set_index("cell").to_csv(source_dir / "counts.csv")
    pd.DataFrame({"EntityID": ["c1", "c2"], "center_x": [10.5, 20.5], "center_y": [30.5, 40.5],
                  "volume": [3, 4]}).to_csv(source_dir / "metadata.csv", index=False)
    options = {"cell_table_only": True, "cells_table": True, "transcripts": False,
        "cells_boundaries": False, "mosaic_images": False, "counts_file": "counts.csv",
        "metadata_file": "metadata.csv", "cell_id_column": "EntityID"}
    config_path = config_for(tmp_path, platform="merscope", source="merscope", export_version="Vizualizer 2.3",
        spatial_unit="cell", coordinate_unit="micrometer", coordinate_system="MERSCOPE global micrometer centers",
        reader_options=options)
    report = execute_import(load_import_config(config_path))
    imported = ad.read_h5ad(tmp_path / "imported/spatial.h5ad")
    assert imported.obs_names.tolist() == ["example:c2", "example:c1"]
    np.testing.assert_array_equal(imported.obsm["spatial"], [[20.5, 40.5], [10.5, 30.5]])
    assert report["source_audit"]["status"] == "passed"
    assert report["source_adapter"]["reordered_metadata_to_counts_axis"] is True
    assert audit_merscope_csv(load_import_config(config_path), tmp_path / "imported/spatial.h5ad",
                              memory_mib=512, block_rows=1)["exact_counts"] is True


def test_merscope_native_reader_import_embeds_independent_source_audit(tmp_path, monkeypatch):
    source_dir = tmp_path / "native_merscope"
    source_dir.mkdir()
    pd.DataFrame({"cell": ["c1", "c2"], "GeneA": [2, 0], "Blank-1": [0, 3]}).to_csv(
        source_dir / "cell_by_gene.csv", index=False)
    pd.DataFrame({"EntityID": ["c1", "c2"], "center_x": [1.5, 2.5], "center_y": [3.5, 4.5],
                  "volume": [10, 11]}).to_csv(source_dir / "cell_metadata.csv", index=False)
    config_path = config_for(tmp_path, platform="merscope", source=str(source_dir),
        export_version="MERSCOPE native reader fixture", spatial_unit="cell",
        coordinate_unit="source_unit", coordinate_system="source centroids; calibration unverified",
        reader_options={"cells_table": True, "transcripts": False, "cells_boundaries": False, "mosaic_images": False},
        save_spatialdata=False)
    config = load_import_config(config_path)
    source = ad.AnnData(X=np.array([[2], [0]], dtype=np.int32),
        obs=pd.DataFrame(index=["c1", "c2"]), var=pd.DataFrame(index=["GeneA"]))
    source.obsm["blank"] = pd.DataFrame([[0], [3]], index=source.obs_names, columns=["Blank-1"])
    source.obsm["spatial"] = np.array([[1.5, 3.5], [2.5, 4.5]])
    class FakeSpatialData:
        tables = {"table": source}
        images = labels = shapes = points = ()
    class FakeReader:
        @staticmethod
        def merscope(path, **kwargs):
            return FakeSpatialData()
    monkeypatch.setitem(__import__("sys").modules, "spatialdata_io", FakeReader())
    monkeypatch.setattr("spatialmapkit.platforms.version", lambda name: "0.7.1")

    report = execute_import(config)

    assert report["source_audit"]["status"] == "passed"
    assert report["source_audit"]["cells"] == 2
    assert report["source_audit"]["blank_probes"] == 1
    assert (tmp_path / "imported/source_audit.json").is_file()


def test_merscope_table_only_rejects_incomplete_or_unsafe_source(tmp_path):
    source_dir = tmp_path / "merscope"
    source_dir.mkdir()
    pd.DataFrame({"cell": ["c1"], "GeneA": [1]}).set_index("cell").to_csv(source_dir / "counts.csv")
    pd.DataFrame({"EntityID": ["c1"], "center_x": [1], "center_y": [2]}).to_csv(source_dir / "metadata.csv", index=False)
    base = {"cell_table_only": True, "cells_table": True, "transcripts": False,
        "cells_boundaries": False, "mosaic_images": False, "counts_file": "counts.csv",
        "metadata_file": "metadata.csv", "cell_id_column": "EntityID"}
    config = {"platform": "merscope", "source": "merscope", "reader_options": base}
    with pytest.raises(ContractError, match="only cells_table enabled"):
        load_import_config(config_for(tmp_path, **dict(config, reader_options=dict(base, mosaic_images=True))))
    with pytest.raises(ContractError, match="same unique cell IDs"):
        from spatialmapkit.merscope_csv import read_merscope_cell_table
        metadata = pd.read_csv(source_dir / "metadata.csv")
        metadata.loc[0, "EntityID"] = "other"
        metadata.to_csv(source_dir / "metadata.csv", index=False)
        read_merscope_cell_table({"source": str(source_dir), "dataset_id": "example", "reader_options": base})


def test_stereoseq_coordinate_observation_ids_are_restricted_to_direct_cellbin_gef(tmp_path):
    with pytest.raises(ContractError, match="only for direct Stereo-seq CellBin GEF"):
        load_import_config(config_for(tmp_path, observation_id_strategy="spatial_coordinate"))


def test_import_records_declared_segmentation_metadata_without_claiming_validation(tmp_path):
    source = table()
    source.write_h5ad(tmp_path / "input.h5ad")
    metadata = {"method": "source cell-bin output; boundary method not reported",
        "software": "SAW", "software_version": "8.1", "geometry_asset": "sample.cellbin.gef",
        "quality_evidence": "not independently assessed"}
    report = execute_import(load_import_config(config_for(tmp_path, segmentation_metadata=metadata)))
    result = ad.read_h5ad(tmp_path / "imported/spatial.h5ad")
    provenance = result.uns["spatialmapkit_input"]
    assert provenance["segmentation_metadata"] == metadata
    assert provenance["segmentation_metadata_status"] == "provided_not_independently_validated"
    assert report["segmentation_metadata"] == metadata
    assert report["segmentation_metadata_status"] == "provided_not_independently_validated"


@pytest.mark.parametrize("metadata", [
    {}, {"method": " "}, {"method": "source", "unknown": "value"}, {"software_version": 8.1},
])
def test_import_rejects_malformed_segmentation_metadata(tmp_path, metadata):
    with pytest.raises(ContractError, match="segmentation_metadata"):
        load_import_config(config_for(tmp_path, segmentation_metadata=metadata))


def test_generic_h5ad_import_source_audit_checks_full_axes_values_and_coordinates(tmp_path):
    source = table()
    source.write_h5ad(tmp_path / "input.h5ad")
    execute_import(load_import_config(config_for(tmp_path)))
    result = audit_h5ad_import(tmp_path / "input.h5ad", tmp_path / "imported/spatial.h5ad",
                               memory_mib=128, block_rows=1)
    assert result["status"] == "passed"
    assert result["exact_original_values"] is True
    assert result["complete_observation_and_feature_axes"] is True
    assert result["coordinates_equal_original"] is True


def test_generic_h5ad_source_audit_rejects_changed_values_and_coordinates(tmp_path):
    source = table()
    source.write_h5ad(tmp_path / "input.h5ad")
    execute_import(load_import_config(config_for(tmp_path)))
    imported_path = tmp_path / "imported/spatial.h5ad"
    changed = ad.read_h5ad(imported_path)
    changed.X[0, 0] += 1
    changed.write_h5ad(imported_path)
    with pytest.raises(ContractError, match="measurement values"):
        audit_h5ad_import(tmp_path / "input.h5ad", imported_path, memory_mib=128)
    changed.X[0, 0] -= 1
    changed.obsm["spatial"][0, 0] += 1
    changed.write_h5ad(imported_path)
    with pytest.raises(ContractError, match="coordinates"):
        audit_h5ad_import(tmp_path / "input.h5ad", imported_path, memory_mib=128)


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


def test_stereoseq_reader_preflight_requires_unambiguous_cell_assets_and_optional_square_bin(tmp_path):
    root = tmp_path / "stereo"
    (root / "041.cellcut").mkdir(parents=True)
    (root / "051.cellcluster").mkdir()
    (root / "04.tissuecut").mkdir()
    (root / "03.register").mkdir()
    (root / "041.cellcut" / "sample.cellbin.gef").touch()
    (root / "051.cellcluster" / "sample.cell.cluster.h5ad").touch()
    config = {"reader_options": {"read_square_bin": True}}
    with pytest.raises(ContractError, match="square-bin"):
        inspect_stereoseq_layout(root, config)

    (root / "04.tissuecut" / "sample.gef").touch()
    result = inspect_stereoseq_layout(root, config)
    assert result["cellbin_gef"] == "sample.cellbin.gef"
    assert result["cell_cluster_h5ad"] == "sample.cell.cluster.h5ad"
    assert result["square_bin_gef"] == "sample.gef"
    assert result["source_layout_validated"] is True

    (root / "041.cellcut" / "ambiguous.cellbin.gef").touch()
    with pytest.raises(ContractError, match="exactly one"):
        inspect_stereoseq_layout(root, config)


def test_stereoseq_preflight_allows_cellbin_only_when_square_bins_disabled(tmp_path):
    root = tmp_path / "stereo"
    (root / "041.cellcut").mkdir(parents=True)
    (root / "051.cellcluster").mkdir()
    (root / "041.cellcut" / "sample.cellbin.gef").touch()
    (root / "051.cellcluster" / "sample.cell.cluster.h5ad").touch()
    with pytest.raises(ContractError, match="03.register and 04.tissuecut"):
        inspect_stereoseq_layout(root, {"reader_options": {"read_square_bin": False}})
    (root / "03.register").mkdir()
    (root / "04.tissuecut").mkdir()
    result = inspect_stereoseq_layout(root, {"reader_options": {"read_square_bin": False}})
    assert result["square_bin_gef"] is None
    assert result["read_square_bin"] is False


def test_stereoseq_rejects_positional_cell_or_gene_mismatch(tmp_path):
    import h5py

    root = tmp_path / "stereo"
    (root / "041.cellcut").mkdir(parents=True)
    (root / "051.cellcluster").mkdir()
    (root / "03.register").mkdir()
    (root / "04.tissuecut").mkdir()
    with h5py.File(root / "041.cellcut" / "sample.cellbin.gef", "w") as f:
        group = f.create_group("cellBin")
        group.create_dataset("cell", data=np.array([(1,), (2,)], dtype=[("id", "i8")]))
        group.create_dataset("gene", data=np.array([(b"g1",), (b"g2",)], dtype=[("gene", "S8")]))
    path = root / "051.cellcluster" / "sample.cell.cluster.h5ad"
    data = ad.AnnData(np.ones((2, 2)), obs=pd.DataFrame(index=["1", "2"]),
                      var=pd.DataFrame(index=["g1", "g2"]))
    data.write_h5ad(path)
    assets = inspect_stereoseq_layout(root, {"reader_options": {"read_square_bin": False}})
    assert validate_stereoseq_axes(root, assets)["exact_order_match"] is True
    data[[1, 0], :].copy().write_h5ad(path)
    with pytest.raises(ContractError, match="must match exactly"):
        validate_stereoseq_axes(root, assets)
    data[:, [1, 0]].copy().write_h5ad(path)
    with pytest.raises(ContractError, match="must match exactly"):
        validate_stereoseq_axes(root, assets)


def test_stereoseq_inspect_reports_selected_native_assets(tmp_path, monkeypatch):
    root = tmp_path / "stereo"
    (root / "041.cellcut").mkdir(parents=True)
    (root / "051.cellcluster").mkdir()
    (root / "04.tissuecut").mkdir()
    (root / "03.register").mkdir()
    (root / "041.cellcut" / "sample.cellbin.gef").touch()
    (root / "051.cellcluster" / "sample.cell.cluster.h5ad").touch()
    (root / "04.tissuecut" / "sample.gef").touch()
    output_parent = tmp_path / "outputs"
    output_parent.mkdir()
    config = {"platform": "stereoseq", "source": str(root), "output": str(output_parent / "out"),
        "export_version": "test-fixture", "coordinate_unit": "source_unit", "estimated_memory_gib": 1,
        "reader_options": {"read_square_bin": True}}
    monkeypatch.setattr("spatialmapkit.platforms.version", lambda _: "0.7.1")
    monkeypatch.setattr("spatialmapkit.platforms.preflight", lambda *args: {"fits": True})
    monkeypatch.setattr("spatialmapkit.platforms.validate_stereoseq_axes", lambda *args: {"exact_order_match": True})
    report = inspect_import(config)
    assert report["stereoseq_assets"]["cellbin_gef"] == "sample.cellbin.gef"
    assert report["stereoseq_assets"]["square_bin_gef"] == "sample.gef"
    assert report["stereoseq_assets"]["axis_validation"]["exact_order_match"] is True
    assert report["coordinate_calibration_verified"] is False


def test_stereoseq_direct_cellbin_gef_import_preserves_axes_counts_and_boundaries(tmp_path):
    import h5py

    source = tmp_path / "sample.cellbin.gef"
    cells = np.array([(0, 10, 20, 0, 2, 3, 2, 5, 0),
                      (1, 11, 21, 2, 1, 3, 1, 4, 0)], dtype=[
        ("id", "u4"), ("x", "i4"), ("y", "i4"), ("offset", "u4"),
        ("geneCount", "u2"), ("expCount", "u2"), ("dnbCount", "u2"),
        ("area", "u2"), ("clusterID", "u2")])
    genes = np.array([(b"ENSMUSG1", b"Duplicate", 0, 1, 1),
                      (b"ENSMUSG2", b"Duplicate", 1, 2, 5),
                      (b"ENSMUSG3", b"Empty", 0, 0, 0)], dtype=[
        ("geneID", "S16"), ("geneName", "S16"), ("offset", "u4"),
        ("cellCount", "u4"), ("expCount", "u4")])
    cell_exp = np.array([(0, 1), (1, 2), (1, 3)], dtype=[("geneID", "u4"), ("count", "u2")])
    gene_exp = np.array([(0, 1), (0, 2), (1, 3)], dtype=[("cellID", "u4"), ("count", "u2")])
    borders = np.full((2, 32, 2), 32767, dtype=np.int16)
    borders[0, :3] = [[-1, -1], [1, -1], [0, 1]]
    borders[1, :3] = [[-1, -1], [1, -1], [0, 1]]
    with h5py.File(source, "w") as gef:
        gef.attrs["version"] = np.array([4], dtype=np.uint32)
        gef.attrs["geftool_ver"] = np.array([1, 2, 2], dtype=np.uint32)
        gef.attrs["resolution"] = np.array([500], dtype=np.uint32)
        gef.attrs["sn"] = "SAMPLE"
        group = gef.create_group("cellBin")
        group.create_dataset("cell", data=cells)
        group.create_dataset("gene", data=genes)
        group.create_dataset("cellExp", data=cell_exp)
        group.create_dataset("geneExp", data=gene_exp)
        group.create_dataset("cellBorder", data=borders)
    output_parent = tmp_path / "outputs"
    output_parent.mkdir()
    config_path = config_for(tmp_path, platform="stereoseq", source=str(source), output=str(output_parent / "import"),
        dataset_id="sample", export_version="SAW 8.1 / GEF format 4", spatial_unit="cell",
        coordinate_unit="source_unit", coordinate_system="GEF cell centroid grid", estimated_memory_gib=0.01)
    config = load_import_config(config_path)
    inspection = inspect_import(config)
    assert inspection["stereoseq_assets"]["cell_count"] == 2
    result = execute_import(config)
    imported = ad.read_h5ad(output_parent / "import" / "spatial.h5ad")
    assert result["source_audit"]["status"] == "passed"
    assert result["source_audit"]["nonzero_entries"] == 3
    assert (output_parent / "import" / "source_audit.json").is_file()
    assert result["source_adapter"]["cell_gene_reverse_index_exact"] is True
    assert result["source_adapter"]["format_version"] == 4
    assert result["source_adapter"]["chip_id"] == "SAMPLE"
    assert imported.obs_names.tolist() == ["sample:0", "sample:1"]
    assert imported.var_names.tolist() == ["ENSMUSG1", "ENSMUSG2", "ENSMUSG3"]
    assert imported.var["gene_name"].tolist() == ["Duplicate", "Duplicate", "Empty"]
    assert imported.X.toarray().tolist() == [[1, 2, 0], [0, 3, 0]]
    assert imported.obsm["spatial"].tolist() == [[10, 20], [11, 21]]
    assert imported.obsm["cell_border_delta"].shape == (2, 32, 2)
    assert imported.obsm["cell_border_valid"].sum(axis=1).tolist() == [3, 3]

    coordinate_config = load_import_config(config_for(tmp_path, platform="stereoseq", source=str(source),
        output=str(output_parent / "coordinate_import"), dataset_id="sample",
        export_version="SAW 8.1 / GEF format 4", spatial_unit="cell", coordinate_unit="source_unit",
        coordinate_system="GEF cell centroid grid", estimated_memory_gib=0.01,
        observation_id_strategy="spatial_coordinate"))
    coordinate_result = execute_import(coordinate_config)
    coordinate_imported = ad.read_h5ad(output_parent / "coordinate_import" / "spatial.h5ad")
    assert coordinate_result["source_audit"]["observation_id_strategy"] == "spatial_coordinate"
    assert coordinate_imported.obs_names.tolist() == ["sample:xy:10:20", "sample:xy:11:21"]
    assert coordinate_imported.obs["source_gef_cell_id"].tolist() == [0, 1]


def test_stereoseq_read_square_bin_option_must_be_boolean(tmp_path):
    with pytest.raises(ContractError, match="must be boolean"):
        load_import_config(config_for(tmp_path, platform="stereoseq", spatial_unit="cell",
            reader_options={"read_square_bin": "false"}))


def test_xenium_polygon_annotation_requires_complete_id_agreement():
    gpd = pytest.importorskip("geopandas", reason="Xenium polygon annotation requires the optional platform environment")
    pytest.importorskip("spatialdata", reason="Xenium polygon annotation requires the optional platform environment")
    from shapely.geometry import box
    from spatialdata import SpatialData
    from spatialdata.models import ShapesModel, TableModel
    source = table()
    source.obs["cell_id"] = source.obs_names
    source.obs["region"] = pd.Categorical(["cell_labels", "cell_labels"])
    source = TableModel.parse(source, region="cell_labels", region_key="region", instance_key="cell_id")
    shapes = ShapesModel.parse(gpd.GeoDataFrame(geometry=[box(0, 0, 1, 1), box(1, 1, 2, 2)], index=["c2", "c1"]))
    with pytest.warns(UserWarning, match="not present"):
        sdata = SpatialData(tables={"table": source}, shapes={"cell_boundaries": shapes})
    before = sdata.shapes["cell_boundaries"].geometry.to_wkt().tolist()
    result = link_xenium_boundaries(sdata, "table")
    assert result["full_cell_id_agreement"] is True
    assert sdata.tables["table"].obs["region"].tolist() == ["cell_boundaries"] * 2
    assert sdata.tables["table"].uns[TableModel.ATTRS_KEY][TableModel.INSTANCE_KEY] == "cell_id"
    assert before == sdata.shapes["cell_boundaries"].geometry.to_wkt().tolist()
    # Even equal lengths are insufficient when one source identity differs.
    sdata.tables["table"].uns[TableModel.ATTRS_KEY][TableModel.REGION_KEY] = "cell_labels"
    sdata.shapes["cell_boundaries"].index = ["c2", "unknown"]
    with pytest.raises(ContractError, match="do not agree"):
        link_xenium_boundaries(sdata, "table")
