"""MERSCOPE cell-table-only import for versioned Vizualizer CSV exports."""
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
from scipy import sparse

from .errors import ContractError, ResourceLimit


def _source_file(root, value, name):
    if not isinstance(value, str) or not value:
        raise ContractError(f"MERSCOPE {name} must be a nonempty relative path")
    root = Path(root).resolve()
    path = (root / value).resolve()
    if path == root or root not in path.parents:
        raise ContractError(f"MERSCOPE {name} must stay inside the source directory")
    if not path.is_file():
        raise ContractError(f"MERSCOPE source file does not exist: {path}")
    return path


def _columns(config):
    options = config["reader_options"]
    return (options.get("cell_id_column", "EntityID"), options.get("coordinate_x_column", "center_x"),
            options.get("coordinate_y_column", "center_y"))


def validate_merscope_files(config):
    """Check declared table paths before creating an output directory."""
    options = config["reader_options"]
    return (_source_file(config["source"], options["counts_file"], "counts_file"),
            _source_file(config["source"], options["metadata_file"], "metadata_file"))


def _read_source(config):
    options = config["reader_options"]
    counts_path = _source_file(config["source"], options["counts_file"], "counts_file")
    metadata_path = _source_file(config["source"], options["metadata_file"], "metadata_file")
    id_column, x_column, y_column = _columns(config)
    counts = pd.read_csv(counts_path, index_col=0, dtype={0: "string"})
    metadata = pd.read_csv(metadata_path, dtype={id_column: "string"})
    if not counts.index.is_unique or not counts.columns.is_unique:
        raise ContractError("MERSCOPE counts must have unique cell and feature IDs")
    if id_column not in metadata or x_column not in metadata or y_column not in metadata:
        raise ContractError("MERSCOPE metadata lacks configured cell ID or centroid columns")
    ids = counts.index.astype(str)
    metadata_ids = metadata[id_column].astype(str)
    if metadata[id_column].isna().any() or not metadata_ids.is_unique or set(ids) != set(metadata_ids):
        raise ContractError("MERSCOPE counts and metadata must have the same unique cell IDs")
    reordered_metadata = metadata_ids.tolist() != ids.tolist()
    metadata = metadata.set_index(metadata_ids, drop=False).loc[ids].copy()
    metadata.index = pd.Index(ids)
    metadata[id_column] = metadata[id_column].astype(str).astype(object)
    values = counts.apply(pd.to_numeric, errors="coerce").to_numpy(dtype=np.float64)
    if not np.isfinite(values).all() or (values < 0).any():
        raise ContractError("MERSCOPE counts must be numeric, finite and nonnegative")
    coordinates = metadata[[x_column, y_column]].apply(pd.to_numeric, errors="coerce").to_numpy(dtype=np.float64)
    if not np.isfinite(coordinates).all():
        raise ContractError("MERSCOPE centroid coordinates must be numeric and finite")
    obs = metadata.copy()
    obs.index = pd.Index([f"{config['dataset_id']}:{cell_id}" for cell_id in ids])
    table = ad.AnnData(sparse.csr_matrix(values), obs=obs,
                       var=pd.DataFrame(index=pd.Index(counts.columns.astype(str))))
    table.obsm["spatial"] = coordinates
    return table, counts_path, metadata_path, (id_column, x_column, y_column), reordered_metadata


def read_merscope_cell_table(config):
    """Import source counts and micrometer centroids without geometry/image inference."""
    table, counts_path, metadata_path, columns, reordered_metadata = _read_source(config)
    provenance = {
        "adapter": "spatialmapkit_merscope_cell_csv_v1",
        "counts_file": str(counts_path), "metadata_file": str(metadata_path),
        "source_cells": table.n_obs, "features": table.n_vars,
        "cell_id_column": columns[0], "coordinate_columns": list(columns[1:]),
        "coordinate_unit": "micrometer", "reordered_metadata_to_counts_axis": reordered_metadata,
        "geometry_scope": "source cell table, metadata and centroids only; no boundaries, transcripts, masks or images imported",
    }
    table.uns["spatialmapkit_merscope_csv"] = provenance
    return table, provenance


def audit_merscope_csv(config, imported_path, *, memory_mib=8192, block_rows=256):
    """Compare every imported source value, ordered axis, metadata field and centroid."""
    if (not isinstance(memory_mib, int) or isinstance(memory_mib, bool) or memory_mib <= 0
            or not isinstance(block_rows, int) or isinstance(block_rows, bool) or block_rows <= 0):
        raise ContractError("memory_mib and block_rows must be positive integers")
    expected, _, _, columns, _ = _read_source(config)
    estimate = expected.n_obs * expected.n_vars * 24 + 256 * 1024**2
    if estimate > memory_mib * 1024**2:
        raise ResourceLimit("MERSCOPE source audit estimate exceeds declared memory_mib")
    imported = ad.read_h5ad(imported_path)
    try:
        if imported.obs_names.tolist() != expected.obs_names.tolist() or imported.var_names.tolist() != expected.var_names.tolist():
            raise ContractError("MERSCOPE imported cell/feature axes differ from source tables")
        if not np.array_equal(imported.obsm.get("spatial"), expected.obsm["spatial"]):
            raise ContractError("MERSCOPE imported centroids differ from source metadata")
        for start in range(0, expected.n_obs, block_rows):
            stop = min(start + block_rows, expected.n_obs)
            difference = sparse.csr_matrix(imported.X[start:stop]) - sparse.csr_matrix(expected.X[start:stop])
            if difference.nnz and np.any(difference.data != 0):
                raise ContractError("MERSCOPE imported counts differ from source matrix")
        try:
            pd.testing.assert_frame_equal(imported.obs, expected.obs, check_dtype=False, check_categorical=False)
        except AssertionError as exc:
            raise ContractError("MERSCOPE imported cell metadata differ from source metadata") from exc
        return {"status": "passed", "cells": expected.n_obs, "features": expected.n_vars,
                "exact_counts": True, "complete_ordered_cell_and_feature_axes": True,
                "exact_centroids": True, "exact_retained_cell_metadata": True,
                "cell_id_column": columns[0], "coordinate_columns": list(columns[1:]),
                "estimated_working_bytes": estimate, "memory_mib": memory_mib,
                "geometry_scope": "cell-table counts and centroids only; no boundary, mask, transcript, image or biological-accuracy claim"}
    finally:
        imported.file.close()
