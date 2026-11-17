import json

import anndata as ad
import numpy as np
import pandas as pd
from scipy import io, sparse

from spatialmapkit.slidetags_split import execute_split, load_split_config
from spatialmapkit.mcp_server import MappingTools


def test_disjoint_split_preserves_paired_values_and_hides_truth(tmp_path, monkeypatch):
    source = tmp_path / "source"
    source.mkdir()
    cells = ["c3", "c1", "c4", "c2", "c5", "c0"]
    genes = ["g3", "g1", "g2", "g4", "g0"]
    peaks = ["p1", "p0"]
    for name, values in (("cell_ids.txt", cells), ("rna_feature_ids.txt", genes), ("atac_feature_ids.txt", peaks)):
        (source / name).write_text("\n".join(values) + "\n")
    rna = np.arange(30).reshape(5, 6)
    atac = np.arange(12).reshape(2, 6)
    io.mmwrite(source / "rna.mtx", sparse.coo_matrix(rna))
    io.mmwrite(source / "atac.mtx", sparse.coo_matrix(atac))
    pd.DataFrame({"cell_id": cells, "x": range(6), "y": range(6)}).to_csv(source / "coordinates.tsv", sep="\t", index=False)
    config = {"schema_version": 1, "source": "source", "output": "output", "dataset_id": "test",
              "query_cells": 2, "cell_seed": 3, "feature_seed": 4, "holdout_fraction": .2,
              "budget": {"memory_gib": 3}}
    (tmp_path / "config.json").write_text(json.dumps(config))
    monkeypatch.setattr(np, "__version__", "2.0.2")
    inspection = MappingTools(tmp_path).call("inspect_operation", {"config_path": "config.json", "operation": "slidetags_split_prepare"})
    assert inspection["operation"] == "slidetags_split_prepare"
    report = execute_split(load_split_config(tmp_path / "config.json"))
    query = ad.read_h5ad(tmp_path / "output/inputs/query_rna.h5ad")
    reference = ad.read_h5ad(tmp_path / "output/inputs/reference_rna.h5ad")
    ref_atac = ad.read_h5ad(tmp_path / "output/inputs/reference_atac.h5ad")
    truth = ad.read_h5ad(tmp_path / "output/truth/query_atac.h5ad")
    held = ad.read_h5ad(tmp_path / "output/truth/query_rna_holdout.h5ad")
    manifest = json.loads((tmp_path / "output/manifest.json").read_text())
    assert set(query.obs_names).isdisjoint(reference.obs_names)
    assert list(ref_atac.obs_names) == list(reference.obs_names)
    assert list(truth.obs_names) == list(query.obs_names)
    assert set(query.var_names).isdisjoint(held.var_names)
    assert report["identity_truth"] is False
    query_holdout = query.uns["spatialmapkit_feature_holdout"]
    truth_holdout = held.uns["spatialmapkit_feature_holdout"]
    assert query_holdout["role"] == "mapping_input_spatial_training_features"
    assert not query_holdout["mapping_input_forbidden"]
    assert truth_holdout["role"] == "evaluator_only_spatial_features"
    assert truth_holdout["mapping_input_forbidden"]
    assert list(query_holdout["training_feature_ids"]) == list(truth_holdout["training_feature_ids"])
    assert list(query_holdout["heldout_feature_ids"]) == list(truth_holdout["heldout_feature_ids"])
    assert manifest["status"] == "completed"
    assert manifest["task"] == "cell_unique"
    assert manifest["dataset_id"] == "test"
    assert manifest["query_cell_ids"] == list(query.obs_names)
    assert manifest["reference_cell_ids"] == list(reference.obs_names)
    for row, cell in enumerate(truth.obs_names):
        np.testing.assert_array_equal(truth.X[row].toarray().ravel(), atac[:, cells.index(cell)])
