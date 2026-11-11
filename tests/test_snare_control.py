import gzip
import json

import anndata as ad
import numpy as np
import pytest
from scipy import sparse
from scipy.io import mmwrite

from spatialmapkit.errors import ContractError
from spatialmapkit.mcp_server import MappingTools
from spatialmapkit.snare_control import source_paths, load_control_config, execute_control
from spatialmapkit.workflow import load_config


def make_source(tmp_path):
    source = tmp_path / "source"
    source.mkdir()
    files = source_paths(source)
    axes = {"cDNA.barcodes.tsv": ["r1", "r2", "r3"], "cDNA.genes.tsv": ["a", "b"],
        "chromatin.barcodes.tsv": ["r3", "r1", "r2"], "chromatin.peaks.tsv": ["p1", "p2", "p3"]}
    for name, values in axes.items():
        with gzip.open(files[name], "wt", encoding="utf-8") as stream:
            stream.write("\n".join(values) + "\n")
    for name, values in (("cDNA", [[1, 4, 2], [3, 1, 5]]), ("chromatin", [[30, 10, 20], [31, 11, 21], [32, 12, 22]])):
        with gzip.open(files[f"{name}.counts.mtx"], "wb") as stream:
            mmwrite(stream, sparse.coo_matrix(np.array(values, dtype=np.int32)), symmetry="general")
    path = tmp_path / "control.json"
    path.write_text(json.dumps({"schema_version": 1, "source": "source", "output": "prepared",
        "query_cells": 2, "budget": {"memory_gib": 2, "disk_gib": 0.001, "timeout_seconds": 60}}))
    return path, files


def test_paired_assay_preparation_aligns_full_pool_and_discloses_self_control(tmp_path):
    path, _ = make_source(tmp_path)
    report = execute_control(load_control_config(path))
    root = tmp_path / "prepared"
    paired = ad.read_h5ad(root / "reference_atac.h5ad")
    np.testing.assert_array_equal(paired.X.toarray(), [[10, 11, 12], [20, 21, 22], [30, 31, 32]])
    assert paired.obs_names.tolist() == ["r1", "r2", "r3"]
    query = ad.read_h5ad(root / "query_rna.h5ad")
    assert query.obs_names.tolist() == ["assay_query:0", "assay_query:1"]
    assert not query.obsm and query.obs.columns.empty
    truth = ad.read_h5ad(root / "evaluator/observed_atac.h5ad")
    np.testing.assert_array_equal(truth.X.toarray(), [[10, 11, 12], [20, 21, 22]])
    assert report["query_in_reference"] is True and report["query_feature_copy"] is True
    mapping = load_config(root / "mapping.json")
    assert mapping["method"] == "cosine" and "identity_truth" not in mapping
    assert not report["spatial_coordinates_invented"] and report["reference_cells"] == 3


def test_paired_control_refuses_partial_pairing_and_mcp_escape(tmp_path):
    path, files = make_source(tmp_path)
    with gzip.open(files["chromatin.barcodes.tsv"], "wt", encoding="utf-8") as stream:
        stream.write("r3\nr1\nunknown\n")
    with pytest.raises(ContractError, match="barcode sets differ"):
        execute_control(load_control_config(path))
    assert (tmp_path / "prepared/failure.json").is_file()
    config = json.loads(path.read_text())
    config.update(source="../outside", output="unused")
    path.write_text(json.dumps(config))
    with pytest.raises(ContractError, match="escapes"):
        MappingTools(tmp_path).call("inspect_operation", {"operation": "snare_control", "config_path": "control.json"})
