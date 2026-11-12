"""Cell-table-only CosMx CSV import for exports without image/label assets."""
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
from scipy import sparse

from .errors import ContractError, ResourceLimit


def _source_file(source, name, default):
    value = default if name not in source else source[name]
    if not isinstance(value, str) or not value:
        raise ContractError(f"CosMx {name} must be a nonempty relative path")
    root = Path(source["_root"]).resolve()
    path = (root / value).resolve()
    if path == root or root not in path.parents:
        raise ContractError(f"CosMx {name} must stay inside the source directory")
    if not path.is_file():
        raise ContractError(f"CosMx source file does not exist: {path}")
    return path


def read_cosmx_cell_table(config):
    """Read expression and per-cell metadata without inventing shapes or images."""
    import csv
    import gzip

    options = dict(config.get("reader_options", {}))
    root = Path(config["source"]).resolve()
    names = dict(options, _root=str(root))
    expression_path = _source_file(names, "expression_file", "exprMat_file.csv.gz")
    metadata_path = _source_file(names, "metadata_file", "metadata_file.csv.gz")
    fov_column = options.get("fov_column", "fov")
    cell_column = options.get("cell_id_column", "cell_ID")
    x_column = options.get("coordinate_x_column", "CenterX_global_px")
    y_column = options.get("coordinate_y_column", "CenterY_global_px")
    unmatched_policy = options.get("unmatched_policy", "fail")
    if unmatched_policy not in {"fail", "exclude"}:
        raise ContractError("CosMx unmatched_policy must be 'fail' or 'exclude'")
    duplicate_policy = options.get("duplicate_policy", "fail")
    if duplicate_policy not in {"fail", "exclude"}:
        raise ContractError("CosMx duplicate_policy must be 'fail' or 'exclude'")

    opener = gzip.open if expression_path.suffix == ".gz" else open
    with opener(expression_path, "rt", encoding="utf-8", newline="") as stream:
        expression_columns = next(csv.reader(stream))
    if len(expression_columns) != len(set(expression_columns)):
        raise ContractError("CosMx expression CSV contains duplicate column names")
    excluded_feature_columns = options.get("exclude_feature_columns", [])
    if (not isinstance(excluded_feature_columns, list)
            or any(not isinstance(column, str) or not column for column in excluded_feature_columns)
            or len(excluded_feature_columns) != len(set(excluded_feature_columns))):
        raise ContractError("CosMx exclude_feature_columns must be a list of unique nonempty column names")
    key_columns = {fov_column, cell_column}
    if not key_columns <= set(expression_columns):
        raise ContractError("CosMx expression CSV lacks configured FOV/cell ID columns")
    if not set(excluded_feature_columns) <= set(expression_columns):
        raise ContractError("CosMx excluded feature columns are absent from the expression CSV")
    feature_columns = [column for column in expression_columns
                       if column not in key_columns and column not in excluded_feature_columns]
    if not feature_columns:
        raise ContractError("CosMx expression CSV has no feature columns")

    expression = pd.read_csv(expression_path, dtype={fov_column: "string", cell_column: "string"})
    metadata = pd.read_csv(metadata_path, dtype={fov_column: "string", cell_column: "string"})
    required_metadata = {fov_column, cell_column, x_column, y_column}
    if not required_metadata <= set(metadata.columns):
        raise ContractError("CosMx metadata CSV lacks configured cell IDs or global coordinates")
    if expression[list(key_columns)].isna().any().any() or metadata[list(key_columns)].isna().any().any():
        raise ContractError("CosMx FOV and cell IDs must be present")

    def stable_ids(frame):
        return (frame[fov_column].astype(str) + "_" + frame[cell_column].astype(str)).tolist()

    expression_ids = stable_ids(expression)
    metadata_ids = stable_ids(metadata)
    source_expression_rows = len(expression_ids)
    source_metadata_rows = len(metadata_ids)
    expression_id_index = pd.Index(expression_ids)
    metadata_id_index = pd.Index(metadata_ids)
    duplicate_expression_mask = expression_id_index.duplicated(keep=False)
    duplicate_metadata_mask = metadata_id_index.duplicated(keep=False)
    duplicate_expression_ids = sorted(set(expression_id_index[duplicate_expression_mask].tolist()))
    duplicate_metadata_ids = sorted(set(metadata_id_index[duplicate_metadata_mask].tolist()))
    expression_keep_rows = np.arange(len(expression_ids))
    metadata_keep_rows = np.arange(len(metadata_ids))
    if (duplicate_expression_ids or duplicate_metadata_ids) and duplicate_policy == "fail":
        raise ContractError("CosMx composite FOV/cell IDs must be unique in each source table")
    if duplicate_policy == "exclude":
        expression_keep_rows = expression_keep_rows[~duplicate_expression_mask]
        metadata_keep_rows = metadata_keep_rows[~duplicate_metadata_mask]
        expression_ids = [cell_id for cell_id, duplicated in zip(expression_ids, duplicate_expression_mask)
                          if not duplicated]
        metadata_ids = [cell_id for cell_id, duplicated in zip(metadata_ids, duplicate_metadata_mask)
                        if not duplicated]
    expression_lookup = set(expression_ids)
    metadata_lookup = set(metadata_ids)
    expression_only = [identifier for identifier in expression_ids if identifier not in metadata_lookup]
    metadata_only = [identifier for identifier in metadata_ids if identifier not in expression_lookup]
    if (expression_only or metadata_only) and unmatched_policy == "fail":
        raise ContractError(f"CosMx tables have unmatched IDs: {len(expression_only)} expression-only, {len(metadata_only)} metadata-only")
    matched_ids = [identifier for identifier in expression_ids if identifier in metadata_lookup]
    if not matched_ids:
        raise ContractError("CosMx tables have no matched cells")

    expression_index = pd.Index(expression_ids)
    metadata_index = pd.Index(metadata_ids)
    row_indices = expression_keep_rows[expression_index.get_indexer(matched_ids)]
    metadata_rows = metadata_keep_rows[metadata_index.get_indexer(matched_ids)]
    matrix_chunks = []
    for start in range(0, len(row_indices), 2048):
        rows = row_indices[start:start + 2048]
        values_frame = expression.iloc[rows][feature_columns].apply(pd.to_numeric, errors="coerce")
        values = values_frame.to_numpy()
        if values.dtype.kind not in "iuf" or not np.isfinite(values).all() or (values < 0).any():
            raise ContractError("CosMx expression values must be numeric, finite and nonnegative")
        matrix_chunks.append(sparse.csr_matrix(values))
    matrix = sparse.vstack(matrix_chunks, format="csr")
    metadata = metadata.iloc[metadata_rows].copy()
    for column in (fov_column, cell_column):
        metadata[column] = pd.Series(metadata[column].astype(str).to_numpy(dtype=object), index=metadata.index)
    coordinates = metadata[[x_column, y_column]].apply(pd.to_numeric, errors="coerce").to_numpy(dtype=np.float64)
    if not np.isfinite(coordinates).all():
        raise ContractError("CosMx global centroid coordinates must be numeric and finite")
    index = [f"{config['dataset_id']}:{identifier}" for identifier in matched_ids]
    metadata.index = pd.Index(index)
    table = ad.AnnData(matrix, obs=metadata,
                       var=pd.DataFrame(index=pd.Index(feature_columns)))
    table.obsm["global"] = coordinates
    provenance = {
        "adapter": "spatialmapkit_cosmx_cell_csv_v1",
        "expression_file": str(expression_path), "metadata_file": str(metadata_path),
        "source_expression_rows": source_expression_rows, "source_metadata_rows": source_metadata_rows,
        "imported_cells": len(matched_ids), "features": len(feature_columns),
        "expression_only_ids": expression_only, "metadata_only_ids": metadata_only,
        "unmatched_policy": unmatched_policy, "duplicate_policy": duplicate_policy,
        "duplicate_expression_ids": duplicate_expression_ids,
        "duplicate_metadata_ids": duplicate_metadata_ids,
        "duplicate_expression_rows_excluded": int(duplicate_expression_mask.sum()),
        "duplicate_metadata_rows_excluded": int(duplicate_metadata_mask.sum()),
        "excluded_nonfeature_columns": excluded_feature_columns,
        "coordinate_columns": [x_column, y_column], "coordinate_unit": "pixel",
        "geometry_scope": "cell-table centroids and source metadata only; no images, cell masks or polygon boundaries imported",
    }
    table.uns["spatialmapkit_cosmx_csv"] = provenance
    return table, provenance


def audit_cosmx_csv(config, imported_path, *, memory_mib=8192):
    """Independently compare the imported CosMx cell table to the selected raw CSV rows."""
    if not isinstance(memory_mib, int) or isinstance(memory_mib, bool) or memory_mib <= 0:
        raise ContractError("memory_mib must be a positive integer")
    expected, provenance = read_cosmx_cell_table(config)
    estimated = expected.n_obs * expected.n_vars * 24 + 256 * 1024**2
    if estimated > memory_mib * 1024**2:
        raise ResourceLimit("CosMx source audit estimate exceeds declared memory_mib")
    imported = ad.read_h5ad(imported_path)
    try:
        if (imported.obs_names.tolist() != expected.obs_names.tolist()
                or imported.var_names.tolist() != expected.var_names.tolist()):
            raise ContractError("CosMx imported cell/feature axes differ from source CSVs")
        if not np.array_equal(imported.obsm.get("spatial"), expected.obsm["global"]):
            raise ContractError("CosMx imported centroids differ from source metadata")
        for start in range(0, expected.n_obs, 256):
            stop = min(start + 256, expected.n_obs)
            difference = sparse.csr_matrix(imported.X[start:stop]) - sparse.csr_matrix(expected.X[start:stop])
            if difference.nnz and np.any(difference.data != 0):
                raise ContractError("CosMx imported counts differ from source expression CSV")
        try:
            pd.testing.assert_frame_equal(imported.obs, expected.obs, check_dtype=False, check_categorical=False)
        except AssertionError as exc:
            raise ContractError("CosMx imported per-cell metadata differ from source CSV")
        return {"status": "passed", "cells": expected.n_obs, "features": expected.n_vars,
                "exact_counts": True, "complete_ordered_cell_and_feature_axes": True,
                "exact_global_centroids": True, "exact_retained_cell_metadata": True,
                "excluded_expression_ids": len(provenance["expression_only_ids"]),
                "excluded_metadata_ids": len(provenance["metadata_only_ids"]),
                "estimated_working_bytes": estimated, "memory_mib": memory_mib,
                "geometry_scope": provenance["geometry_scope"],
                "claim": "exact cell-table counts, IDs, metadata and centroids; no mask, boundary, image or biological-accuracy claim"}
    finally:
        imported.file.close()
