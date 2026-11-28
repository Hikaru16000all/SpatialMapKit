import json

import anndata as ad
import numpy as np
import pandas as pd
import pytest
from scipy import sparse

from spatialmapkit.cli import main
from spatialmapkit.errors import ContractError
from spatialmapkit.rna_capacity import estimate_cytospace_rna_capacity


def _write_spatial(path, matrix):
    ad.AnnData(
        X=matrix,
        obs=pd.DataFrame(index=["spot-a", "spot-b", "spot-zero"]),
        var=pd.DataFrame(index=["gene-1", "gene-2", "gene-3"]),
    ).write_h5ad(path)


def test_cytospace_rna_capacity_matches_native_formula_and_preserves_zero_spot(tmp_path):
    values = np.asarray([[1, 2, 0], [3, 5, 0], [0, 0, 0]], dtype=np.int32)
    spatial_path = tmp_path / "spatial.h5ad"
    _write_spatial(spatial_path, sparse.csr_matrix(values))

    result = estimate_cytospace_rna_capacity(
        spatial_path, tmp_path / "capacity.csv", dataset_id="d", slice_id="s",
        split_id="all", mean_cell_numbers=5, block_rows=1, memory_mib=128)

    table = pd.read_csv(result["output"]).set_index("spot_id")
    assert table.index.tolist() == ["spot-a", "spot-b", "spot-zero"]
    content = np.log2(values * (1e6 / np.maximum(values.sum(axis=1), 1)[:, None]) + 1).sum(axis=1)
    slope, intercept = np.polyfit([content.min(), content.mean()], [0, 5], 1)
    expected = (slope * content + intercept).astype(np.int64)
    np.testing.assert_array_equal(table.cell_count.to_numpy(), expected)
    assert table.loc["spot-zero", "cell_count"] == 0
    assert set(table.capacity_source) == {"cytospace_rna_estimate"}
    manifest = json.loads((tmp_path / "capacity.csv.manifest.json").read_text(encoding="utf-8"))
    assert manifest["truth_used"] is False
    assert manifest["input_layer"] == "X"
    assert manifest["method_source"] == "CytoSPACE 1.1.0"


def test_cytospace_rna_capacity_dense_and_sparse_blocks_agree(tmp_path):
    values = np.asarray([[1, 2, 0], [3, 5, 0], [2, 0, 1]], dtype=np.int32)
    dense_path, sparse_path = tmp_path / "dense.h5ad", tmp_path / "sparse.h5ad"
    _write_spatial(dense_path, values)
    _write_spatial(sparse_path, sparse.csr_matrix(values))

    dense = estimate_cytospace_rna_capacity(
        dense_path, tmp_path / "dense.csv", dataset_id="d", slice_id="s",
        split_id="all", block_rows=2, memory_mib=128)
    sparse_result = estimate_cytospace_rna_capacity(
        sparse_path, tmp_path / "sparse.csv", dataset_id="d", slice_id="s",
        split_id="all", block_rows=1, memory_mib=128)

    dense_counts = pd.read_csv(dense["output"]).cell_count.to_numpy()
    sparse_counts = pd.read_csv(sparse_result["output"]).cell_count.to_numpy()
    np.testing.assert_array_equal(dense_counts, sparse_counts)


def test_cytospace_rna_capacity_rejects_normalized_values_and_degenerate_fit(tmp_path):
    normalized = tmp_path / "normalized.h5ad"
    _write_spatial(normalized, np.asarray([[0.1, 0.2, 0], [1, 0.5, 0], [0, 0, 0]]))
    with pytest.raises(ContractError, match="integer counts"):
        estimate_cytospace_rna_capacity(
            normalized, tmp_path / "normalized.csv", dataset_id="d", slice_id="s",
            split_id="all", memory_mib=128)

    constant = tmp_path / "constant.h5ad"
    _write_spatial(constant, np.asarray([[1, 0, 0], [1, 0, 0], [1, 0, 0]], dtype=np.int32))
    with pytest.raises(ContractError, match="undefined"):
        estimate_cytospace_rna_capacity(
            constant, tmp_path / "constant.csv", dataset_id="d", slice_id="s",
            split_id="all", memory_mib=128)


def test_capacity_cli_accepts_cytospace_rna_estimate(tmp_path, capsys):
    spatial_path = tmp_path / "spatial.h5ad"
    _write_spatial(spatial_path, np.asarray([[1, 2, 0], [3, 5, 0], [0, 0, 0]], dtype=np.int32))
    assert main([
        "estimate-capacity", "--rna", str(spatial_path),
        "--dataset-id", "d", "--slice-id", "s", "--split-id", "all",
        "--mean-cell-numbers", "5", "--memory-mib", "128",
        "--output", str(tmp_path / "capacity.csv")]) == 0
    assert '"capacity_source": "cytospace_rna_estimate"' in capsys.readouterr().out
