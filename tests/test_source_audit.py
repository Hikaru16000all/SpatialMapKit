import anndata as ad
import gzip
import h5py
import numpy as np
import pandas as pd
import pytest
import json
from scipy import sparse

from spatialmapkit.errors import ContractError, ResourceLimit
from spatialmapkit.source_audit import audit_10x_import, audit_xenium_import, audit_xenium_boundaries, audit_mapping_transfer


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


def test_visium_hd_parquet_coordinates_are_aligned_to_filtered_barcodes(tmp_path):
    expression = sparse.csc_matrix([[1, 0], [0, 2]], dtype=np.int32)
    source = tmp_path / "filtered.h5"
    with h5py.File(source, "w") as handle:
        matrix = handle.create_group("matrix")
        for name, value in (("data", expression.data), ("indices", expression.indices),
                            ("indptr", expression.indptr), ("shape", expression.shape)):
            matrix.create_dataset(name, data=value)
        matrix.create_dataset("barcodes", data=np.array([b"b2", b"b1"]))
        matrix.create_group("features").create_dataset("id", data=np.array([b"g1", b"g2"]))
    imported = ad.AnnData(expression.T.tocsr(), obs=pd.DataFrame(index=["b2", "b1"]),
        var=pd.DataFrame(index=["g1", "g2"]), obsm={"spatial": np.array([[20., 200.], [10., 100.]])})
    target = tmp_path / "canonical.h5ad"
    imported.write_h5ad(target)
    positions = tmp_path / "tissue_positions.parquet"
    pd.DataFrame({"barcode": ["b1", "unused", "b2"], "pxl_col_in_fullres": [10., 999., 20.],
                  "pxl_row_in_fullres": [100., 999., 200.]}).to_parquet(positions)
    report = audit_10x_import(source, target, positions_path=positions)
    assert report["coordinates_equal_original"] is True
    imported.obsm["spatial"][0, 0] += 1
    imported.write_h5ad(target)
    with pytest.raises(ContractError, match="coordinates"):
        audit_10x_import(source, target, positions_path=positions)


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


def test_xenium_cells_csv_audit_preserves_panel_controls_and_centroids(tmp_path):
    original = sparse.csc_matrix([[1, 2], [3, 4], [5, 6]], dtype=np.int32)
    with h5py.File(tmp_path / "cell_feature_matrix.h5", "w") as handle:
        matrix = handle.create_group("matrix")
        for name, value in (("data", original.data), ("indices", original.indices),
                            ("indptr", original.indptr), ("shape", original.shape)):
            matrix.create_dataset(name, data=value)
        matrix.create_dataset("barcodes", data=np.array([b"c1", b"c2"]))
        features = matrix.create_group("features")
        features.create_dataset("id", data=np.array([b"g1", b"g2", b"control"]))
        features.create_dataset("name", data=np.array([b"Gene A", b"Gene B", b"Control"]))
        features.create_dataset("feature_type", data=np.array([b"Gene Expression", b"Gene Expression", b"Negative Control Probe"]))
    cells = pd.DataFrame({"cell_id": ["c1", "c2"], "x_centroid": [1., 2.], "y_centroid": [3., 4.]})
    with gzip.open(tmp_path / "cells.csv.gz", "wt", encoding="utf-8", newline="") as stream:
        cells.to_csv(stream, index=False)
    with gzip.open(tmp_path / "gene_panel.json.gz", "wt", encoding="utf-8") as stream:
        json.dump({"panel": "test"}, stream)
    canonical = ad.AnnData(original.T.tocsr(), obs=pd.DataFrame(index=["c1", "c2"]),
        var=pd.DataFrame({"feature_type": ["Gene Expression", "Gene Expression", "Negative Control Probe"],
                          "feature_name": ["Gene A", "Gene B", "Control"]},
                         index=["g1", "g2", "control"]))
    canonical.obsm["spatial"] = cells[["x_centroid", "y_centroid"]].to_numpy()
    target = tmp_path / "canonical.h5ad"
    canonical.write_h5ad(target)
    report = audit_xenium_import(tmp_path, target)
    assert report["all_original_features_preserved"] is True
    assert report["coordinates_equal_original"] is True
    assert report["segmentation_geometry_present"] is False
    canonical[:, :2].write_h5ad(target)
    with pytest.raises(ContractError, match="complete source feature axis"):
        audit_xenium_import(tmp_path, target)


def test_xenium_gene_panel_audit_requires_complete_gene_axis_but_allows_controls_excluded(tmp_path):
    from spatialmapkit.source_audit import audit_xenium_gene_panel
    original = sparse.csc_matrix([[1, 2], [3, 4], [5, 6]], dtype=np.int32)
    with h5py.File(tmp_path / "cell_feature_matrix.h5", "w") as handle:
        matrix = handle.create_group("matrix")
        for name, value in (("data", original.data), ("indices", original.indices),
                            ("indptr", original.indptr), ("shape", original.shape)):
            matrix.create_dataset(name, data=value)
        matrix.create_dataset("barcodes", data=np.array([b"c1", b"c2"]))
        features = matrix.create_group("features")
        features.create_dataset("id", data=np.array([b"g1", b"g2", b"control"]))
        features.create_dataset("name", data=np.array([b"Gene A", b"Gene B", b"Control"]))
        features.create_dataset("feature_type", data=np.array([b"Gene Expression", b"Gene Expression", b"Negative Control Probe"]))
    cells = pd.DataFrame({"cell_id": ["c1", "c2"], "x_centroid": [1., 2.], "y_centroid": [3., 4.]})
    with gzip.open(tmp_path / "cells.csv.gz", "wt", encoding="utf-8", newline="") as stream:
        cells.to_csv(stream, index=False)
    canonical = ad.AnnData(original[:2].T.tocsr(), obs=pd.DataFrame(index=["c1", "c2"]),
        var=pd.DataFrame({"feature_type": ["Gene Expression", "Gene Expression"]}, index=["g1", "g2"]))
    canonical.obsm["spatial"] = cells[["x_centroid", "y_centroid"]].to_numpy()
    target = tmp_path / "genes.h5ad"
    canonical.write_h5ad(target)
    report = audit_xenium_gene_panel(tmp_path, target)
    assert report["all_gene_expression_features_preserved"] is True
    assert report["excluded_non_gene_features"] == 1
    canonical[:, :1].write_h5ad(target)
    with pytest.raises(ContractError, match="every ordered Gene Expression ID"):
        audit_xenium_gene_panel(tmp_path, target)


def test_source_polygon_audit_detects_vertex_and_transform_changes(tmp_path):
    import geopandas as gpd
    from shapely.geometry import Polygon
    from spatialdata import SpatialData
    from spatialdata.models import ShapesModel, TableModel
    from spatialdata.transformations import Scale, set_transformation
    vertices = np.array([[0., 0.], [2., 0.], [1., 2.], [0., 0.]])
    shapes = {}
    for name in ("cell_boundaries", "nucleus_boundaries"):
        pd.DataFrame({"cell_id": ["c1"] * 4, "vertex_x": vertices[:, 0],
                      "vertex_y": vertices[:, 1]}).to_parquet(tmp_path / f"{name}.parquet")
        shapes[name] = ShapesModel.parse(gpd.GeoDataFrame(geometry=[Polygon(vertices)], index=["c1"]),
                                        transformations={"global": Scale([2., 2.], axes=("x", "y"))})
    (tmp_path / "experiment.xenium").write_text(json.dumps({"pixel_size": 0.5}))
    table = ad.AnnData(np.ones((1, 2)), obs=pd.DataFrame({"cell_id": ["c1"],
        "region": pd.Categorical(["cell_boundaries"])}, index=["c1"]))
    table = TableModel.parse(table, region="cell_boundaries", region_key="region", instance_key="cell_id")
    sdata = SpatialData(shapes=shapes, tables={"table": table})
    assert audit_xenium_boundaries(tmp_path, sdata)["saved_table_cell_polygon_association"]
    set_transformation(sdata.shapes["cell_boundaries"], Scale([3., 3.], axes=("x", "y")), to_coordinate_system="global")
    with pytest.raises(ContractError, match="transform"):
        audit_xenium_boundaries(tmp_path, sdata)
    set_transformation(sdata.shapes["cell_boundaries"], Scale([2., 2.], axes=("x", "y")), to_coordinate_system="global")
    sdata.shapes["cell_boundaries"].loc["c1", "geometry"] = Polygon(vertices * 2)
    with pytest.raises(ContractError, match="vertices"):
        audit_xenium_boundaries(tmp_path, sdata)


def test_mapping_transfer_audit_aligns_reordered_axes_and_detects_corruption(tmp_path):
    reference = ad.AnnData(sparse.csr_matrix([[1, 0, 3], [0, 4, 5], [6, 7, 0]], dtype=np.int32),
        obs=pd.DataFrame(index=["r1", "r2", "r3"]), var=pd.DataFrame(index=["g1", "g2", "g3"]))
    reference_path = tmp_path / "reference.h5ad"
    reference.write_h5ad(reference_path)
    selected = reference[[2, 0], [2, 0, 1]].copy()
    selected.obs["reference_id"] = ["r3", "r1"]
    selected.obs["spatial_id"] = ["s2", "s1"]
    selected.obs_names = ["assignment:0", "assignment:1"]
    selected.uns["spatialmapkit_transfer"] = {
        "value_semantics": "selected_original_measurements", "generated_values": False}
    selected_path = tmp_path / "selected.h5ad"
    selected.write_h5ad(selected_path)
    report = audit_mapping_transfer(reference_path, selected_path, block_features=1)
    assert report["exact_original_values"] is True
    assert report["selected_cells"] == 2 and report["reference_features"] == 3

    selected.X = selected.X.copy()
    selected.X[0, 0] = 99
    selected.write_h5ad(selected_path)
    with pytest.raises(ContractError, match="value differs for spatial_id=s2"):
        audit_mapping_transfer(reference_path, selected_path, block_features=1)


def test_mapping_transfer_audit_reads_dense_reference_rows_in_selected_id_order(tmp_path):
    reference = ad.AnnData(np.asarray([[1, 0, 3], [0, 4, 5], [6, 7, 0]], dtype=np.int32),
        obs=pd.DataFrame(index=["r1", "r2", "r3"]), var=pd.DataFrame(index=["g1", "g2", "g3"]))
    selected = reference[[2, 0], [2, 0, 1]].copy()
    selected.obs["reference_id"] = ["r3", "r1"]
    selected.obs["spatial_id"] = ["s2", "s1"]
    selected.obs_names = ["assignment:0", "assignment:1"]
    selected.uns["spatialmapkit_transfer"] = {
        "value_semantics": "selected_original_measurements", "generated_values": False}
    reference_path, selected_path = tmp_path / "dense_reference.h5ad", tmp_path / "selected.h5ad"
    reference.write_h5ad(reference_path)
    selected.write_h5ad(selected_path)

    report = audit_mapping_transfer(reference_path, selected_path, block_features=1)

    assert report["exact_original_values"] is True


def test_mapping_transfer_audit_allows_repeated_spots_with_zero_capacity_units(tmp_path):
    reference = ad.AnnData(sparse.csr_matrix([[1, 0], [0, 4], [6, 7]], dtype=np.int32),
        obs=pd.DataFrame(index=["r1", "r2", "r3"]), var=pd.DataFrame(index=["g1", "g2"]))
    selected = reference.copy()
    selected.obs["reference_id"] = ["r1", "r2", "r3"]
    selected.obs["spatial_id"] = ["p1", "p1", "p2"]
    selected.obs_names = ["assignment:0", "assignment:1", "assignment:2"]
    selected.uns["spatialmapkit_transfer"] = {
        "task": "spot_capacity", "expected_spatial_ids": ["p1", "p2", "p3"],
        "value_semantics": "selected_original_measurements", "generated_values": False}
    reference_path, selected_path = tmp_path / "reference.h5ad", tmp_path / "selected.h5ad"
    reference.write_h5ad(reference_path)
    selected.write_h5ad(selected_path)
    report = audit_mapping_transfer(reference_path, selected_path)
    assert report["exact_original_values"] is True
    assert report["task"] == "spot_capacity" and report["selected_cells"] == 3


def test_mapping_transfer_audit_requires_ids_budget_and_value_disclosure(tmp_path):
    reference = ad.AnnData(np.asarray([[1., 2.], [3., 4.]]),
        obs=pd.DataFrame(index=["r1", "r2"]), var=pd.DataFrame(index=["g1", "g2"]))
    selected = reference[[0]].copy()
    selected.obs["reference_id"] = ["r1"]
    selected.obs["spatial_id"] = ["s1"]
    selected.uns["spatialmapkit_transfer"] = {
        "value_semantics": "selected_original_measurements", "generated_values": False}
    reference_path, selected_path = tmp_path / "reference.h5ad", tmp_path / "selected.h5ad"
    reference.write_h5ad(reference_path)
    selected.write_h5ad(selected_path)
    with pytest.raises(ResourceLimit, match="memory_mib"):
        audit_mapping_transfer(reference_path, selected_path, memory_mib=1)
    selected.uns["spatialmapkit_transfer"]["generated_values"] = True
    selected.write_h5ad(selected_path)
    with pytest.raises(ContractError, match="original-measurement provenance"):
        audit_mapping_transfer(reference_path, selected_path)
