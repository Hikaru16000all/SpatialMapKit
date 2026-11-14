import json
import gzip

import anndata as ad
import h5py
import numpy as np
import pandas as pd
from scipy import io, sparse

from examples.benchmark.prepare_mibc_geo_rna_holdout import prepare


def _write(path, accession, n_cells, offset=0):
    values = np.arange(n_cells * 10, dtype=np.int32).reshape(n_cells, 10) + offset
    obs = pd.DataFrame(index=[f"cell-{i}" for i in range(n_cells)])
    obj = ad.AnnData(sparse.csr_matrix(values), obs=obs,
                     var=pd.DataFrame(index=[f"gene-{i}" for i in range(10)]))
    obj.write_h5ad(path)


def _write_10x(path, n_cells, offset=0):
    path.mkdir()
    values = np.arange(n_cells * 10, dtype=np.int32).reshape(n_cells, 10) + offset
    with gzip.open(path / "barcodes.tsv.gz", "wt", encoding="utf-8") as stream:
        stream.write("\n".join(f"cell-{i}" for i in range(n_cells)) + "\n")
    with gzip.open(path / "features.tsv.gz", "wt", encoding="utf-8") as stream:
        stream.write("\n".join(f"gene-{i}\tGene {i}\tGene Expression" for i in range(10)) + "\n")
    with gzip.open(path / "matrix.mtx.gz", "wb") as stream:
        io.mmwrite(stream, sparse.coo_matrix(values.T))


def _write_10x_h5(path, n_cells, offset=0):
    values = np.arange(n_cells * 11, dtype=np.int32).reshape(11, n_cells) + offset
    values[-1] += 1
    matrix = sparse.csc_matrix(values)
    with h5py.File(path, "w") as stream:
        group = stream.create_group("matrix")
        group.create_dataset("data", data=matrix.data)
        group.create_dataset("indices", data=matrix.indices)
        group.create_dataset("indptr", data=matrix.indptr)
        group.create_dataset("shape", data=matrix.shape)
        string = h5py.string_dtype(encoding="utf-8")
        group.create_dataset("barcodes", data=[f"cell-{i}" for i in range(n_cells)], dtype=string)
        features = group.create_group("features")
        features.create_dataset("id", data=[f"gene-{i}" for i in range(10)] + ["control-1"], dtype=string)
        features.create_dataset("feature_type", data=["Gene Expression"] * 10 + ["Negative Control Probe"], dtype=string)


def test_mibc_holdout_keeps_full_axes_and_separates_evaluator_files(tmp_path):
    query_path = tmp_path / "query.h5ad"
    _write(query_path, "GSM-Q", 12)
    refs = []
    for i in range(8):
        path = tmp_path / f"ref-{i}"
        _write_10x(path, 4, 1000 * i)
        refs.append({"accession": f"GSM-R{i}", "path": str(path)})
    config = {"schema_version": 1, "query_accession": "GSM-Q", "query": str(query_path),
              "reference_samples": refs, "output": str(tmp_path / "prepared"),
              "feature_seed": 19, "holdout_fraction": 0.2,
              "budget": {"memory_gib": 2, "disk_gib": 1, "threads": 1,
                         "timeout_seconds": 300, "max_output_gib": 1}}
    config_path = tmp_path / "config.json"
    config_path.write_text(json.dumps(config), encoding="utf-8")

    manifest = prepare(config_path)

    query = ad.read_h5ad(tmp_path / "prepared/inputs/query_rna.h5ad")
    reference = ad.read_h5ad(tmp_path / "prepared/inputs/reference_rna.h5ad")
    query_truth = ad.read_h5ad(tmp_path / "prepared/truth/query_rna_holdout.h5ad")
    reference_truth = ad.read_h5ad(tmp_path / "prepared/truth/reference_rna_holdout.h5ad")
    assert query.n_obs == 12
    assert reference.n_obs == 32
    assert list(query.obs_names) == list(query_truth.obs_names)
    assert list(reference.obs_names) == list(reference_truth.obs_names)
    assert query.var_names.is_unique and reference.var_names.is_unique
    assert set(query.var_names).isdisjoint(query_truth.var_names)
    assert set(reference.var_names).isdisjoint(reference_truth.var_names)
    assert all(name.startswith("GSM-R") for name in reference.obs_names)
    assert manifest["cell_identity_truth"] is False
    assert manifest["mapping_truth_separated"] is True
    assert manifest["code_version"]["git_commit"]
    assert len(manifest["reference_sources"]) == 8
    np.testing.assert_array_equal(query_truth.X.toarray()[0], np.arange(10).reshape(1, 10)[0][
        [int(name.split("-")[1]) for name in query_truth.var_names]])


def test_mibc_holdout_reads_10x_hdf5_and_id_joins_coordinates(tmp_path):
    query_path = tmp_path / "query.h5"
    _write_10x_h5(query_path, 12)
    coordinate_path = tmp_path / "cells.csv.gz"
    cells = pd.DataFrame({"cell_id": [f"cell-{i}" for i in reversed(range(12))],
                          "x_centroid": np.arange(12, dtype=float)[::-1] + 100,
                          "y_centroid": np.arange(12, dtype=float)[::-1] + 200})
    cells.to_csv(coordinate_path, index=False, compression="gzip")
    refs = []
    for i in range(8):
        path = tmp_path / f"ref-{i}"
        _write_10x(path, 4, 1000 * i)
        refs.append({"accession": f"GSM-R{i}", "path": str(path)})
    config = {"schema_version": 1, "query_accession": "GSM-Q", "query": str(query_path),
              "query_metadata": {"path": str(coordinate_path), "id_column": "cell_id",
                                 "coordinate_columns": ["x_centroid", "y_centroid"]},
              "reference_samples": refs, "output": str(tmp_path / "prepared-h5"),
              "feature_seed": 19, "holdout_fraction": 0.2,
              "budget": {"memory_gib": 2, "disk_gib": 1, "threads": 1,
                         "timeout_seconds": 300, "max_output_gib": 1}}
    config_path = tmp_path / "config-h5.json"
    config_path.write_text(json.dumps(config), encoding="utf-8")

    manifest = prepare(config_path)

    query = ad.read_h5ad(tmp_path / "prepared-h5/inputs/query_rna.h5ad")
    source_ids = [str(cell).split(":", 1)[1] for cell in query.obs_names]
    expected = cells.set_index("cell_id").loc[source_ids, ["x_centroid", "y_centroid"]].to_numpy()
    np.testing.assert_array_equal(query.obsm["spatial"], expected)
    assert query.n_vars == 8
    assert manifest["shared_stable_features"] == 10
    assert manifest["query_source_format"] == "10x_hdf5"
    assert manifest["query_metadata_source"] == str(coordinate_path)
    assert manifest["query_cells"] == 12
