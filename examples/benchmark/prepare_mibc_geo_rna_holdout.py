"""Prepare an explicitly scoped MIBC GEO-matrix RNA transfer case."""
import argparse
import gzip
import json
from pathlib import Path

import anndata as ad
import h5py
import numpy as np
import pandas as pd
from scipy import sparse
from scipy import io

from spatialmapkit.resources import Budget, preflight
from spatialmapkit.workflow import code_identity


def _load(path, accession, memory_gib, *, metadata=None):
    path = Path(path)
    if path.is_dir():
        matrices = list(path.glob("*_matrix.mtx.gz"))
        if len(matrices) == 1:
            prefix = matrices[0].name[:-len("matrix.mtx.gz")]
            required = [matrices[0], path / f"{prefix}features.tsv.gz", path / f"{prefix}barcodes.tsv.gz"]
        else:
            required = [path / name for name in ("matrix.mtx.gz", "features.tsv.gz", "barcodes.tsv.gz")]
        if len(matrices) > 1 or any(not item.is_file() for item in required):
            raise ValueError(f"{accession}: expected exactly one complete 10x MTX matrix and axis pair")
        with gzip.open(required[0], "rt", encoding="utf-8") as stream:
            if stream.readline().strip().lower() != "%%matrixmarket matrix coordinate integer general":
                raise ValueError(f"{accession}: expected integer Matrix Market counts")
            shape_line = next((line for line in stream if not line.startswith("%")), "")
        n_features, n_cells, declared_entries = map(int, shape_line.split())
        estimate = declared_entries * 64 + (n_features + n_cells) * 256 + 256 * 1024**2
        if estimate > memory_gib * 1024**3:
            raise ValueError(f"{accession}: source matrix exceeds declared memory budget")
        with gzip.open(required[2], "rt", encoding="utf-8") as stream:
            cells = [line.rstrip("\r\n") for line in stream]
        with gzip.open(required[1], "rt", encoding="utf-8") as stream:
            feature_rows = [line.rstrip("\r\n").split("\t") for line in stream]
        if (len(cells) != n_cells or len(set(cells)) != n_cells or
                any(not cell.strip() for cell in cells) or len(feature_rows) != n_features or
                any(len(row) != 3 or row[2] != "Gene Expression" for row in feature_rows)):
            raise ValueError(f"{accession}: source feature or barcode axes are invalid")
        gene_ids = [row[0] for row in feature_rows]
        if len(set(gene_ids)) != len(gene_ids) or any(not gene.strip() for gene in gene_ids):
            raise ValueError(f"{accession}: source gene IDs must be unique and nonempty")
        with gzip.open(required[0], "rb") as stream:
            source_matrix = io.mmread(stream)
        if source_matrix.shape != (n_features, n_cells) or source_matrix.nnz != declared_entries:
            raise ValueError(f"{accession}: Matrix Market dimensions or entry count disagree")
        if (not np.isfinite(source_matrix.data).all() or (source_matrix.data < 0).any() or
                not np.equal(source_matrix.data, np.floor(source_matrix.data)).all()):
            raise ValueError(f"{accession}: source counts must be nonnegative integers")
        matrix = source_matrix.tocsr().T.tocsr()
        if matrix.nnz != declared_entries:
            raise ValueError(f"{accession}: duplicate or zero source entries are not accepted")
        data = ad.AnnData(matrix, obs=pd.DataFrame(index=cells), var=pd.DataFrame(index=gene_ids))
    elif path.is_file() and path.suffix.lower() == ".h5":
        with h5py.File(path, "r") as source:
            if "matrix" not in source:
                raise ValueError(f"{accession}: expected a 10x HDF5 matrix group")
            group = source["matrix"]
            required = {"data", "indices", "indptr", "shape", "barcodes", "features"}
            if required - set(group) or not {"id", "feature_type"} <= set(group["features"]):
                raise ValueError(f"{accession}: 10x HDF5 matrix or feature axes are incomplete")
            shape = tuple(int(value) for value in group["shape"][:])
            if len(shape) != 2 or shape[0] < 1 or shape[1] < 1:
                raise ValueError(f"{accession}: invalid 10x HDF5 matrix shape")
            feature_types = group["features"]["feature_type"].asstr()[:]
            feature_ids = group["features"]["id"].asstr()[:]
            barcodes = group["barcodes"].asstr()[:]
            if len(feature_types) != shape[0] or len(feature_ids) != shape[0] or len(barcodes) != shape[1]:
                raise ValueError(f"{accession}: 10x HDF5 axes disagree with matrix dimensions")
            gene_rows = np.flatnonzero(feature_types == "Gene Expression")
            gene_ids = [str(feature_ids[index]) for index in gene_rows]
            cell_ids = [str(value) for value in barcodes]
            if (not len(gene_rows) or any(not name.strip() for name in gene_ids)
                    or len(set(gene_ids)) != len(gene_ids) or len(set(cell_ids)) != len(cell_ids)
                    or any(not name.strip() for name in cell_ids)):
                raise ValueError(f"{accession}: Gene Expression feature or barcode IDs are invalid")
            nnz = int(group["data"].shape[0])
            estimate = nnz * 32 + (shape[0] + shape[1]) * 256 + 256 * 1024**2
            if estimate > memory_gib * 1024**3:
                raise ValueError(f"{accession}: source matrix exceeds declared memory budget")
            values = group["data"][:]
            indices = group["indices"][:]
            indptr = group["indptr"][:]
            if (len(indices) != nnz or len(indptr) != shape[1] + 1
                    or indptr[0] != 0 or indptr[-1] != nnz or np.any(np.diff(indptr) < 0)):
                raise ValueError(f"{accession}: invalid 10x HDF5 sparse index arrays")
            if (not np.isfinite(values).all() or (values < 0).any()
                    or not np.equal(values, np.floor(values)).all()
                    or (indices < 0).any() or (indices >= shape[0]).any()):
                raise ValueError(f"{accession}: source counts or sparse row indices are invalid")
            source_matrix = sparse.csc_matrix((values, indices, indptr), shape=shape)
            source_matrix.sum_duplicates()
            source_matrix.eliminate_zeros()
            if source_matrix.nnz != nnz:
                raise ValueError(f"{accession}: duplicate or explicit zero source entries are not accepted")
            matrix = source_matrix[gene_rows, :].T.tocsr()
        data = ad.AnnData(matrix, obs=pd.DataFrame(index=cell_ids),
                          var=pd.DataFrame(index=gene_ids))
    else:
        data = ad.read_h5ad(path)
    if data.n_obs == 0 or data.n_vars < 2:
        raise ValueError(f"{accession}: matrix axes are empty or too small")
    obs_ids = data.obs_names.astype(str).tolist()
    var_ids = data.var_names.astype(str).tolist()
    if len(set(obs_ids)) != len(obs_ids) or len(set(var_ids)) != len(var_ids):
        raise ValueError(f"{accession}: observation and feature IDs must be unique")
    values = data.X.data if sparse.issparse(data.X) else np.asarray(data.X)
    if not np.isfinite(values).all() or (values < 0).any():
        raise ValueError(f"{accession}: expression values must be finite and nonnegative")
    matrix = sparse.csr_matrix(data.X)
    data.obs_names = [f"{accession}:{cell}" for cell in obs_ids]
    data.obs["source_sample"] = accession
    data.var_names = var_ids
    if metadata is not None:
        metadata_path = Path(metadata["path"])
        table = pd.read_csv(metadata_path, compression="infer")
        id_column = metadata["id_column"]
        coordinate_columns = metadata["coordinate_columns"]
        if id_column not in table or set(coordinate_columns) - set(table.columns):
            raise ValueError(f"{accession}: declared coordinate metadata columns are missing")
        metadata_ids = table[id_column].astype(str).tolist()
        if (len(set(metadata_ids)) != len(metadata_ids) or any(not value.strip() for value in metadata_ids)
                or set(metadata_ids) != set(obs_ids)):
            raise ValueError(f"{accession}: coordinate metadata IDs must exactly match the complete cell axis")
        try:
            coordinates = table.set_index(id_column).loc[obs_ids, coordinate_columns].to_numpy(dtype=float)
        except (TypeError, ValueError) as exc:
            raise ValueError(f"{accession}: coordinates must be numeric") from exc
        if coordinates.shape != (len(obs_ids), len(coordinate_columns)) or not np.isfinite(coordinates).all():
            raise ValueError(f"{accession}: coordinates must be finite and aligned to every cell")
        data.obsm["spatial"] = coordinates
    return data, matrix


def prepare(config_path):
    config_path = Path(config_path).resolve()
    config = json.loads(config_path.read_text(encoding="utf-8-sig"))
    required = {"schema_version", "query_accession", "query", "reference_samples", "output",
                "feature_seed", "holdout_fraction", "budget"}
    if set(config) - (required | {"query_metadata"}) or not required <= set(config) or config["schema_version"] != 1:
        raise ValueError("config has missing/unknown fields or unsupported schema")
    def resolve(value):
        path = Path(value)
        return path if path.is_absolute() else (config_path.parent / path).resolve()
    output = resolve(config["output"])
    if output.exists() or not output.parent.is_dir():
        raise ValueError("output must be new and its parent must exist")
    samples = config["reference_samples"]
    if not isinstance(samples, list) or len(samples) != 8 or len({x["accession"] for x in samples}) != 8:
        raise ValueError("reference_samples must declare the eight distinct complete GEO samples")
    input_paths = [resolve(config["query"]), *(resolve(x["path"]) for x in samples)]
    query_metadata = config.get("query_metadata")
    if query_metadata is not None:
        if (not isinstance(query_metadata, dict)
                or set(query_metadata) != {"path", "id_column", "coordinate_columns"}
                or not isinstance(query_metadata["path"], str)
                or not isinstance(query_metadata["id_column"], str)
                or not isinstance(query_metadata["coordinate_columns"], list)
                or len(query_metadata["coordinate_columns"]) not in {2, 3}
                or any(not isinstance(value, str) or not value for value in query_metadata["coordinate_columns"])
                or len(set(query_metadata["coordinate_columns"])) != len(query_metadata["coordinate_columns"])
                or query_metadata["id_column"] in query_metadata["coordinate_columns"]):
            raise ValueError("query_metadata must declare a file, ID column and two or three unique coordinates")
        query_metadata = {**query_metadata, "path": str(resolve(query_metadata["path"]))}
        input_paths.append(Path(query_metadata["path"]))
    if any(not path.is_file() and not path.is_dir() for path in input_paths):
        raise ValueError("all complete imported input matrices must exist")
    budget = Budget(**config["budget"])
    input_bytes = sum(sum(item.stat().st_size for item in path.iterdir() if item.is_file())
                      if path.is_dir() else path.stat().st_size for path in input_paths)
    resource_plan = preflight(input_bytes * 8 + 256 * 1024**2, budget, output.parent)
    estimated_output_bytes = max(256 * 1024**2, input_bytes * 2)
    if estimated_output_bytes > budget.max_output_gib * 1024**3:
        raise ValueError("estimated output exceeds declared max_output_gib")
    resource_plan["estimated_output_bytes"] = estimated_output_bytes
    fraction = config["holdout_fraction"]
    if isinstance(fraction, bool) or not isinstance(fraction, (int, float)) or not 0 < fraction < 1:
        raise ValueError("holdout_fraction must be between zero and one")
    query_accession = config["query_accession"]
    query, query_matrix = _load(resolve(config["query"]), query_accession, budget.memory_gib,
                                metadata=query_metadata)
    refs, ref_matrices = [], []
    for sample in samples:
        ref, matrix = _load(resolve(sample["path"]), sample["accession"], budget.memory_gib)
        refs.append(ref)
        ref_matrices.append(matrix)
    shared = sorted(set(query.var_names).intersection(*(set(x.var_names) for x in refs)))
    if len(shared) < 10:
        raise ValueError("fewer than ten stable features are shared across all declared inputs")
    rng = np.random.default_rng(config["feature_seed"])
    feature_order = rng.permutation(len(shared))
    held_count = int(len(shared) * fraction)
    if held_count < 1 or len(shared) - held_count < 2:
        raise ValueError("held-out and matching feature domains are too small")
    held_ids = [shared[i] for i in feature_order[:held_count]]
    match_ids = [shared[i] for i in feature_order[held_count:]]

    def select(data, matrix, ids):
        index = {name: i for i, name in enumerate(data.var_names)}
        return matrix[:, [index[name] for name in ids]].tocsr()

    query_match = select(query, query_matrix, match_ids)
    query_held = select(query, query_matrix, held_ids)
    ref_obs = pd.concat([x.obs for x in refs], axis=0)
    if not ref_obs.index.is_unique:
        raise ValueError("namespaced reference cell IDs are not unique")
    ref_match = sparse.vstack([select(x, m, match_ids) for x, m in zip(refs, ref_matrices)], format="csr")
    ref_held = sparse.vstack([select(x, m, held_ids) for x, m in zip(refs, ref_matrices)], format="csr")
    output.mkdir()
    (output / "inputs").mkdir()
    (output / "truth").mkdir()
    def write(matrix, obs, features, destination, *, spatial=False):
        obj = ad.AnnData(matrix, obs=obs.copy(), var=pd.DataFrame(index=features))
        if spatial and "spatial" in query.obsm:
            obj.obsm["spatial"] = query.obsm["spatial"].copy()
        obj.uns["spatialmapkit_source"] = {
            "study": "GSE326225+GSE326226", "query_accession": query_accession,
            "scope": "exact GEO-deposited matrices; reported paper cohort completeness unresolved",
            "identity_truth": False}
        obj.write_h5ad(destination, compression="gzip")
        written = ad.read_h5ad(destination, backed="r")
        try:
            if written.shape != matrix.shape or written.obs_names.tolist() != obs.index.tolist() or written.var_names.tolist() != list(features):
                raise ValueError(f"written axes differ from source selection: {destination}")
            for start in range(0, matrix.shape[0], 1024):
                stop = min(start + 1024, matrix.shape[0])
                source_block = sparse.csr_matrix(matrix[start:stop])
                written_block = sparse.csr_matrix(written.X[start:stop])
                if (written_block - source_block).nnz:
                    raise ValueError(f"written values differ from source selection: {destination}")
        finally:
            written.file.close()
    write(query_match, query.obs, match_ids, output / "inputs/query_rna.h5ad", spatial=True)
    write(ref_match, ref_obs, match_ids, output / "inputs/reference_rna.h5ad")
    write(query_held, query.obs, held_ids, output / "truth/query_rna_holdout.h5ad", spatial=True)
    write(ref_held, ref_obs, held_ids, output / "truth/reference_rna_holdout.h5ad")
    manifest = {
        "operation": "prepare_mibc_geo_rna_holdout", "schema_version": 1,
        "code_version": code_identity(), "numpy_version": np.__version__,
        "query_accession": query_accession, "query_source": str(resolve(config["query"])),
        "query_source_format": ("10x_hdf5" if resolve(config["query"]).suffix.lower() == ".h5"
                                else "h5ad_or_10x_mtx"),
        "query_metadata_source": query_metadata["path"] if query_metadata else None,
        "query_coordinate_columns": query_metadata["coordinate_columns"] if query_metadata else None,
        "reference_accessions": [x["accession"] for x in samples],
        "reference_sources": {x["accession"]: str(resolve(x["path"])) for x in samples},
        "query_cells": query.n_obs, "reference_cells": len(ref_obs),
        "shared_stable_features": len(shared), "matching_features": len(match_ids),
        "heldout_features": len(held_ids), "feature_seed": config["feature_seed"],
        "holdout_fraction": fraction, "matching_feature_ids": match_ids,
        "heldout_feature_ids": held_ids, "query_ids_namespaced": True,
        "reference_ids_namespaced_by_geo_sample": True,
        "cell_identity_truth": False,
        "claim_limit": "held-out measured RNA transfer on exact GEO-deposited matrices; not cell identity or complete-paper-cohort validation",
        "mapping_truth_separated": True,
    }
    (output / "manifest.json").write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")
    (output / "preflight.json").write_text(json.dumps(
        {**resource_plan, "input_file_bytes": input_bytes}, indent=2) + "\n", encoding="utf-8")
    return manifest


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("config", type=Path)
    args = parser.parse_args()
    manifest = prepare(args.config)
    print(json.dumps({key: manifest[key] for key in (
        "operation", "query_accession", "reference_accessions", "query_cells",
        "reference_cells", "shared_stable_features", "matching_features",
        "heldout_features", "feature_seed", "holdout_fraction",
        "cell_identity_truth", "mapping_truth_separated")}, indent=2))


if __name__ == "__main__":
    main()
