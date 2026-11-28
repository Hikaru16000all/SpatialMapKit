import json

import anndata as ad
import numpy as np
import pandas as pd
import pytest
from scipy import sparse

from spatialmapkit.errors import ContractError
from spatialmapkit.paired_spatial_subquery import (
    inspect_spatial_subquery,
    load_subquery_config,
    prepare_spatial_subquery,
)
from spatialmapkit.operations import operation_api


def _write_sources(root):
    rna_path = root / "rna.h5ad"
    protein_path = root / "protein.h5ad"
    rna_ids = ["a", "b", "c", "d"]
    rna = ad.AnnData(X=sparse.csr_matrix([[1, 0], [0, 2], [3, 0], [0, 4]]),
        obs=pd.DataFrame({"hidden_label": ["x", "y", "z", "w"]}, index=rna_ids),
        var=pd.DataFrame(index=["g2", "g1"]))
    rna.obsm["spatial"] = np.asarray([[10, 1], [20, 2], [30, 3], [40, 4]])
    rna.write_h5ad(rna_path)
    protein_ids = ["d", "c", "b", "a"]
    protein = ad.AnnData(X=sparse.csr_matrix([[8, 80], [7, 70], [6, 60], [5, 50]]),
        obs=pd.DataFrame({"hidden_label": ["w", "z", "y", "x"]}, index=protein_ids),
        var=pd.DataFrame(index=["p1", "p2"]))
    protein.obsm["spatial"] = np.asarray([[40, 4], [30, 3], [20, 2], [10, 1]])
    protein.write_h5ad(protein_path)
    return rna_path, protein_path


def test_frozen_spatial_subquery_keeps_rna_and_truth_separate_and_exact(tmp_path):
    rna_path, protein_path = _write_sources(tmp_path)
    manifest_path = tmp_path / "query.json"
    manifest_path.write_text(json.dumps({"schema_version": 1,
        "status": "frozen_coordinate_only_split", "task": "cell_unique",
        "query_sample_size": 2, "query_ids": ["c", "a"]}))
    config_path = tmp_path / "subquery.json"
    output = tmp_path / "prepared"
    config_path.write_text(json.dumps({"schema_version": 1, "rna_source": str(rna_path),
        "protein_source": str(protein_path), "query_manifest": str(manifest_path),
        "protein_feature_ids": ["p2"], "output": str(output),
        "budget": {"memory_gib": 2, "disk_gib": 0.01, "threads": 1,
                   "timeout_seconds": 60, "max_output_gib": 1}}))
    config = load_subquery_config(config_path)
    loader, inspector, worker = operation_api("paired_spatial_subquery_prepare")
    assert loader(config_path)["query_manifest"] == str(manifest_path)
    assert inspector(config)["query_cells"] == 2
    assert worker == "spatialmapkit.paired_spatial_subquery_worker"
    assert inspect_spatial_subquery(config)["paired_query_coordinate_axis_exact"]
    result = prepare_spatial_subquery(config)
    assert result["all_saved_values_and_coordinates_exact"]
    query = ad.read_h5ad(output / "query_rna.h5ad")
    evaluator = ad.read_h5ad(output / "evaluator_protein.h5ad")
    assert query.obs_names.tolist() == evaluator.obs_names.tolist() == ["c", "a"]
    assert query.obs.columns.tolist() == evaluator.obs.columns.tolist() == []
    assert query.var_names.tolist() == ["g2", "g1"]
    assert evaluator.var_names.tolist() == ["p2"]
    np.testing.assert_array_equal(query.X.toarray(), [[3, 0], [1, 0]])
    np.testing.assert_array_equal(evaluator.X.toarray(), [[70], [50]])
    np.testing.assert_array_equal(query.obsm["spatial"], evaluator.obsm["spatial"])


def test_frozen_spatial_subquery_rejects_unpaired_selected_coordinates(tmp_path):
    rna_path, protein_path = _write_sources(tmp_path)
    protein = ad.read_h5ad(protein_path)
    protein.obsm["spatial"][1, 0] += 1
    protein.write_h5ad(protein_path, compression="gzip")
    manifest_path = tmp_path / "query.json"
    manifest_path.write_text(json.dumps({"schema_version": 1,
        "status": "frozen_coordinate_only_split", "task": "cell_unique",
        "query_sample_size": 1, "query_ids": ["c"]}))
    config = {"rna_source": str(rna_path), "protein_source": str(protein_path),
        "query_manifest": str(manifest_path), "protein_feature_ids": ["p1"],
        "output": str(tmp_path / "out"),
        "budget": {"memory_gib": 2, "disk_gib": 0.01, "threads": 1,
                   "timeout_seconds": 60, "max_output_gib": 1}}
    with pytest.raises(ContractError, match="coordinates are not exactly aligned"):
        inspect_spatial_subquery(config)


def test_frozen_spot_subquery_preserves_spot_capacity_task(tmp_path):
    rna_path, protein_path = _write_sources(tmp_path)
    manifest_path = tmp_path / "spots.json"
    manifest_path.write_text(json.dumps({"schema_version": 1,
        "status": "frozen_coordinate_only_split", "task": "spot_capacity",
        "query_sample_size": 2, "query_ids": ["d", "b"]}))
    config = {"rna_source": str(rna_path), "protein_source": str(protein_path),
        "query_manifest": str(manifest_path), "protein_feature_ids": ["p1"],
        "output": str(tmp_path / "spot_out"),
        "budget": {"memory_gib": 2, "disk_gib": 0.01, "threads": 1,
                   "timeout_seconds": 60, "max_output_gib": 1}}
    inspection = inspect_spatial_subquery(config)
    assert inspection["task"] == "spot_capacity"
    assert inspection["query_unit"] == "spot"
    assert inspection["query_units"] == 2
