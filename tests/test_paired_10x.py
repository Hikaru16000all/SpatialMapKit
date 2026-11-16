import h5py
import numpy as np
import pytest
from scipy import sparse

from spatialmapkit.errors import ContractError, ResourceLimit
from spatialmapkit.paired_10x import read_paired_10x, prepare_assay_control, prepare_assay_holdout, prepare_paired_reference
from spatialmapkit.data import import_10x_reference


def test_paired_matrix_market_directory_preserves_source_values(tmp_path):
    import gzip
    import json
    from scipy import io
    from spatialmapkit.mcp_server import MappingTools
    from spatialmapkit.paired_reference_audit import audit_paired_reference

    source = tmp_path / "matrix"
    source.mkdir()
    with gzip.open(source / "barcodes.tsv.gz", "wt") as stream:
        stream.write("c2\nc1\n")
    with gzip.open(source / "features.tsv.gz", "wt") as stream:
        stream.write("g1\tG1\tGene Expression\np1\tCD1\tAntibody Capture\ng2\tG2\tGene Expression\n")
    with gzip.open(source / "matrix.mtx.gz", "wb") as stream:
        io.mmwrite(stream, sparse.coo_matrix([[1, 2], [9, 8], [3, 4]], dtype=np.int32))
    assays, info = read_paired_10x(source)
    assert assays["rna"].obs_names.tolist() == assays["protein"].obs_names.tolist() == ["c2", "c1"]
    np.testing.assert_array_equal(assays["rna"].X.toarray(), [[1, 3], [2, 4]])
    np.testing.assert_array_equal(assays["protein"].X.toarray(), [[9], [8]])
    assert info["rna_features"] == 2 and info["protein_features"] == 1
    result = prepare_paired_reference(source, tmp_path / "full_reference")
    assert result["complete_value_and_axis_roundtrip"] and result["spatial_or_donor_pairing_verified"] is False
    audit = audit_paired_reference(source, tmp_path / "full_reference", tmp_path / "audit.json")
    assert audit["assays"]["protein"]["all_values_exact"]
    audit_config = {"schema_version": 1, "source": "matrix", "reference": "full_reference",
                    "output": "bounded_audit", "budget": {"memory_gib": 2}}
    (tmp_path / "audit_config.json").write_text(json.dumps(audit_config))
    assert MappingTools(tmp_path).call("inspect_operation", {"config_path": "audit_config.json", "operation": "paired_reference_audit"})["source_cells"] == 2
    import anndata as ad
    protein_path = tmp_path / "full_reference/reference_protein.h5ad"
    altered = ad.read_h5ad(protein_path)
    altered.X.data[0] += 1
    altered.write_h5ad(protein_path)
    with pytest.raises(ContractError, match="values differ"):
        audit_paired_reference(source, tmp_path / "full_reference", tmp_path / "bad_audit.json")
    config = {"schema_version": 1, "source": "matrix", "output": "bounded_reference", "budget": {"memory_gib": 2}}
    (tmp_path / "paired.json").write_text(json.dumps(config))
    inspection = MappingTools(tmp_path).call("inspect_operation", {"config_path": "paired.json", "operation": "paired_reference_prepare"})
    assert inspection["source_cells"] == 2 and inspection["source_features"] == 3
    with pytest.raises(ContractError, match="explicit dataset_id"):
        prepare_assay_holdout(source, tmp_path / "holdout")
    with pytest.raises(ResourceLimit):
        read_paired_10x(source, memory_gib=.01)


def test_original_feature_types_and_barcodes_preserve_paired_values(tmp_path):
    import json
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
    with pytest.raises(ContractError, match="explicit dataset_id"):
        prepare_assay_holdout(path, tmp_path / "missing_dataset_id")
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
    holdout_source = tmp_path / "holdout_source.h5"
    holdout_values = sparse.csc_matrix([[1, 2, 3, 4], [4.5, 0, 2.5, 1],
                                        [3, 4, 5, 6], [0, 7.25, 1, 2]])
    with h5py.File(holdout_source, "w") as handle:
        matrix = handle.create_group("matrix")
        for name, array in (("data", holdout_values.data), ("indices", holdout_values.indices),
                            ("indptr", holdout_values.indptr), ("shape", holdout_values.shape)):
            matrix.create_dataset(name, data=array)
        matrix.create_dataset("barcodes", data=[b"c2", b"c1", b"c3", b"c4"])
        features = matrix.create_group("features")
        features.create_dataset("id", data=[b"g1", b"p1", b"g2", b"p2"])
        features.create_dataset("name", data=[b"G1", b"CD3E", b"G2", b"CD8A"])
        features.create_dataset("feature_type", data=[b"Gene Expression", b"Protein Expression",
                                                        b"Gene Expression", b"Protein Expression"])
    holdout_cells = tmp_path / "holdout_cells.csv.gz"
    pd.DataFrame({"cell_id": ["c2", "c1", "c3", "c4"], "x_centroid": [10., 20., 30., 40.],
                  "y_centroid": [30., 40., 50., 60.]}).to_csv(holdout_cells, index=False, compression="gzip")
    spatial_holdout = prepare_assay_holdout(holdout_source, tmp_path / "spatial_holdout",
        dataset_id="xenium_spatial_protein_v1", cells_csv=holdout_cells, test_fraction=0.25, seed=7,
        mapping_budget={"memory_gib": 16, "disk_gib": 3, "timeout_seconds": 1800,
                        "max_output_gib": 9})
    assert spatial_holdout["dataset_id"] == "xenium_spatial_protein_v1"
    assert spatial_holdout["claim"].startswith("random cell holdout within one spatially measured specimen")
    query = ad.read_h5ad(tmp_path / "spatial_holdout/query_rna.h5ad")
    assert query.obsm["spatial"].shape == (1, 2)
    split = json.loads((tmp_path / "spatial_holdout/split_manifest.json").read_text())
    assert split["spatial_coordinates_imported"] is True
    mapping_config = json.loads((tmp_path / "spatial_holdout/mapping_cosine.json").read_text())
    assert mapping_config["budget"]["memory_gib"] == 16
    campaign = json.loads((tmp_path / "spatial_holdout/campaign_run.json").read_text())
    operation = json.loads((tmp_path / "spatial_holdout/campaign_run_operation.json").read_text())
    assert campaign["total_timeout_seconds"] == 4200
    assert operation["budget"]["memory_gib"] == 17
    assert operation["budget"]["max_output_gib"] == 18.5
    bad_cells = tmp_path / "bad_cells.csv.gz"
    pd.read_csv(holdout_cells).iloc[::-1].to_csv(bad_cells, index=False, compression="gzip")
    with pytest.raises(ContractError, match="complete ordered HDF5 barcode axis"):
        prepare_assay_holdout(holdout_source, tmp_path / "bad_spatial_holdout",
            dataset_id="xenium_spatial_protein_v1", cells_csv=bad_cells, test_fraction=0.25, seed=7)
    report = prepare_assay_control(path, tmp_path / "control", query_cells=1)
    assert report["query_in_reference"] and report["complete_original_count_and_axis_roundtrip"]
    np.testing.assert_array_equal(ad.read_h5ad(tmp_path / "control/evaluator/observed_protein.h5ad").X.toarray(), [[9]])
    with pytest.raises(ResourceLimit):
        read_paired_10x(path, memory_gib=0.01)
    with h5py.File(path, "r+") as handle:
        handle["matrix/barcodes"][1] = b"c2"
    with pytest.raises(ContractError, match="duplicate"):
        read_paired_10x(path)


def test_xenium_protein_expression_preserves_scaled_values_and_semantics(tmp_path):
    path = tmp_path / "xenium_gene_protein.h5"
    values = sparse.csc_matrix([[1, 2], [4.5, 0], [3, 4], [0, 7.25]], dtype=np.float32)
    with h5py.File(path, "w") as handle:
        matrix = handle.create_group("matrix")
        for name, array in (("data", values.data), ("indices", values.indices), ("indptr", values.indptr), ("shape", values.shape)):
            matrix.create_dataset(name, data=array)
        matrix.create_dataset("barcodes", data=[b"cell-b", b"cell-a"])
        features = matrix.create_group("features")
        features.create_dataset("id", data=[b"g1", b"p1", b"g2", b"p2"])
        features.create_dataset("name", data=[b"G1", b"CD3E", b"G2", b"CD8A"])
        features.create_dataset("feature_type", data=[b"Gene Expression", b"Protein Expression",
                                                        b"Gene Expression", b"Protein Expression"])
        handle.attrs["protein_scaling_factor"] = 10

    assays, info = read_paired_10x(path)
    assert assays["rna"].obs_names.tolist() == assays["protein"].obs_names.tolist() == ["cell-b", "cell-a"]
    np.testing.assert_array_equal(assays["protein"].X.toarray(), [[4.5, 0], [0, 7.25]])
    assert info["protein_feature_type"] == "Protein Expression"
    assert info["protein_value_semantics"] == "scaled_mean_protein_intensity"
    assert info["protein_scaling_factor"] == 10
    assert info["other_feature_types"] == []

    result = prepare_paired_reference(path, tmp_path / "xenium_reference")
    assert result["complete_value_and_axis_roundtrip"]
    assert result["protein_value_semantics"] == "scaled_mean_protein_intensity"
    from spatialmapkit.paired_reference_audit import audit_paired_reference
    audit = audit_paired_reference(path, tmp_path / "xenium_reference", tmp_path / "xenium_audit.json")
    assert audit["assays"]["protein"]["all_values_exact"]
    assert audit["protein_scaling_factor"] == 10
