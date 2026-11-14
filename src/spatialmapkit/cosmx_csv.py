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


def read_bruker_raw_fov(config):
    """Aggregate one Bruker raw FOV's endogenous target calls by declared CellId."""
    import csv

    options = config.get("reader_options", {})
    root = Path(config["source"]).resolve()
    calls_path = _source_file(dict(options, _root=str(root)), "call_table_file", "")
    stats_path = _source_file(dict(options, _root=str(root)), "cell_stats_file", "")
    labels_path = _source_file(dict(options, _root=str(root)), "cell_labels_file", "")
    expected_fov = str(options.get("fov_id", ""))
    if not expected_fov:
        raise ContractError("Bruker raw CosMx import requires an explicit fov_id")

    cells = []
    with stats_path.open("r", encoding="utf-8-sig", newline="") as stream:
        reader = csv.DictReader(stream)
        required = {"CellId", "CenterX", "CenterY", "Area"}
        if not required <= set(reader.fieldnames or ()):
            raise ContractError("Bruker Cell_Stats lacks cell ID, centroid or area columns")
        for row in reader:
            cell_id = row["CellId"]
            if not cell_id or cell_id == "0":
                raise ContractError("Bruker Cell_Stats must contain positive source cell IDs")
            try:
                x, y, area = float(row["CenterX"]), float(row["CenterY"]), int(row["Area"])
            except (TypeError, ValueError) as exc:
                raise ContractError("Bruker Cell_Stats centroids and areas must be numeric") from exc
            if not np.isfinite([x, y]).all() or area <= 0:
                raise ContractError("Bruker Cell_Stats centroids and areas must be finite and positive")
            cells.append((cell_id, x, y, area, row))
    cell_ids = [row[0] for row in cells]
    if not cell_ids or len(cell_ids) != len(set(cell_ids)):
        raise ContractError("Bruker Cell_Stats must contain unique cell IDs")
    cell_id_set = set(cell_ids)

    target_indices = {}
    aggregated = {}
    class_counts = {}
    unassigned_rows = 0
    assigned_rows = 0
    with calls_path.open("r", encoding="utf-8-sig", newline="") as stream:
        reader = csv.DictReader(stream)
        required = {"CellId", "target", "target_idx", "target_count_per_feature", "codeclass", "fov"}
        if not required <= set(reader.fieldnames or ()):
            raise ContractError("Bruker complete-code call table lacks required cell/target/count columns")
        for row in reader:
            if row["fov"] != expected_fov:
                raise ContractError("Bruker call table contains a different FOV than the declared fov_id")
            cell_id, target, codeclass = row["CellId"], row["target"], row["codeclass"]
            class_counts[codeclass] = class_counts.get(codeclass, 0) + 1
            if cell_id == "0":
                unassigned_rows += 1
                continue
            if cell_id not in cell_id_set:
                raise ContractError("Bruker calls reference a cell absent from Cell_Stats")
            assigned_rows += 1
            if codeclass != "Endogenous":
                continue
            if not target:
                raise ContractError("Bruker endogenous target names must be present")
            try:
                target_index = int(row["target_idx"])
                value = int(row["target_count_per_feature"])
            except (TypeError, ValueError) as exc:
                raise ContractError("Bruker target indices and call counts must be integers") from exc
            if value <= 0:
                raise ContractError("Bruker endogenous call counts must be positive")
            prior = target_indices.setdefault(target, target_index)
            if prior != target_index:
                raise ContractError("Bruker target names do not map to one stable target_idx")
            aggregated[(cell_id, target)] = aggregated.get((cell_id, target), 0) + value
    if not aggregated:
        raise ContractError("Bruker raw FOV has no assigned endogenous calls")
    ordered_targets = sorted(target_indices, key=lambda target: (target_indices[target], target))
    if len(set(target_indices.values())) != len(target_indices):
        raise ContractError("Bruker target_idx values do not uniquely identify target names")
    target_lookup = {target: i for i, target in enumerate(ordered_targets)}
    cell_lookup = {cell: i for i, cell in enumerate(cell_ids)}
    rows, columns, values = [], [], []
    for (cell, target), value in aggregated.items():
        rows.append(cell_lookup[cell]); columns.append(target_lookup[target]); values.append(value)
    matrix = sparse.csr_matrix((np.asarray(values, dtype=np.int64), (rows, columns)),
                               shape=(len(cell_ids), len(ordered_targets)))
    metadata = pd.DataFrame([row[4] for row in cells], index=[f"{config['dataset_id']}:{expected_fov}:{cell}" for cell in cell_ids])
    metadata["source_cell_id"] = cell_ids
    coordinates = np.asarray([[row[1], row[2]] for row in cells], dtype=np.float64)
    table = ad.AnnData(matrix, obs=metadata, var=pd.DataFrame(index=pd.Index(ordered_targets)))
    table.obsm["fov_local"] = coordinates
    provenance = {
        "adapter": "spatialmapkit_cosmx_bruker_raw_fov_v1", "fov_id": expected_fov,
        "call_table_file": str(calls_path), "cell_stats_file": str(stats_path),
        "cell_labels_file": str(labels_path), "source_cells": len(cell_ids),
        "source_targets": len(ordered_targets), "assigned_call_rows": assigned_rows,
        "unassigned_cell_id_zero_rows": unassigned_rows, "call_rows_by_codeclass": class_counts,
        "included_codeclass": "Endogenous", "excluded_codeclasses_from_expression": {
            key: value for key, value in class_counts.items() if key != "Endogenous"},
        "aggregation": "sum target_count_per_feature by exact source CellId and target name",
        "coordinate_columns": ["CenterX", "CenterY"], "coordinate_unit": "pixel",
        "coordinate_system": "FOV-local image pixel coordinates; global transform not applied",
        "geometry_scope": "source cell-label raster is audited by source ID and pixel area; raster is not embedded in H5AD",
    }
    table.uns["spatialmapkit_cosmx_bruker_raw_fov"] = provenance
    return table, provenance


def audit_bruker_raw_fov(config, imported_path, *, memory_mib=8192):
    """Compare imported counts, axes and centroids to raw calls, stats and label raster."""
    import pandas as pd
    from PIL import Image

    options = config["reader_options"]
    names = dict(options, _root=str(Path(config["source"]).resolve()))
    labels_path = _source_file(names, "cell_labels_file", "")
    calls_path = _source_file(names, "call_table_file", "")
    stats_path = _source_file(names, "cell_stats_file", "")
    stats = pd.read_csv(stats_path, dtype={"CellId": "string"})
    calls = pd.read_csv(calls_path, dtype={"CellId": "string", "target": "string",
                                           "codeclass": "string", "fov": "string"})
    if not {"CellId", "CenterX", "CenterY", "Area"} <= set(stats.columns):
        raise ContractError("Bruker Cell_Stats lacks source ID, centroid or area fields")
    if not {"CellId", "target", "target_idx", "target_count_per_feature", "codeclass", "fov"} <= set(calls.columns):
        raise ContractError("Bruker call table lacks source ID, target, count or class fields")
    if calls["fov"].isna().any() or set(calls["fov"].astype(str)) != {str(options["fov_id"])}:
        raise ContractError("Bruker source audit found a different or missing FOV ID")
    cell_ids = stats["CellId"].astype(str).tolist()
    if not cell_ids or "0" in cell_ids or len(cell_ids) != len(set(cell_ids)):
        raise ContractError("Bruker Cell_Stats IDs must be unique positive source IDs")
    if calls["CellId"].isna().any():
        raise ContractError("Bruker calls contain missing CellId values")
    assigned_ids = set(calls.loc[calls["CellId"].astype(str) != "0", "CellId"].astype(str))
    if not assigned_ids <= set(cell_ids):
        raise ContractError("Bruker calls reference cells absent from Cell_Stats")
    endogenous = calls[(calls["CellId"].astype(str) != "0")
                       & (calls["codeclass"] == "Endogenous")].copy()
    endogenous["target_idx"] = pd.to_numeric(endogenous["target_idx"], errors="coerce")
    endogenous["target_count_per_feature"] = pd.to_numeric(
        endogenous["target_count_per_feature"], errors="coerce")
    indices = endogenous[["target_idx", "target_count_per_feature"]].to_numpy(dtype=np.float64)
    if (not np.isfinite(indices).all() or (indices[:, 0] != np.floor(indices[:, 0])).any()
            or (indices[:, 1] != np.floor(indices[:, 1])).any() or (indices[:, 1] <= 0).any()):
        raise ContractError("Bruker source target indices/counts must be finite positive integers")
    target_links = endogenous[["target", "target_idx"]].drop_duplicates()
    if target_links["target"].isna().any() or target_links["target_idx"].isna().any():
        raise ContractError("Bruker endogenous source targets or indices are missing")
    if target_links["target"].duplicated().any() or target_links["target_idx"].duplicated().any():
        raise ContractError("Bruker endogenous target names and target indices must map one-to-one")
    target_links = target_links.sort_values(["target_idx", "target"], kind="stable")
    target_names = target_links["target"].astype(str).tolist()
    target_lookup = {target: index for index, target in enumerate(target_names)}
    cell_lookup = {cell: index for index, cell in enumerate(cell_ids)}
    grouped = (endogenous.groupby(["CellId", "target"], sort=False, observed=True)
               ["target_count_per_feature"].sum())
    row_indices = [cell_lookup[str(cell)] for cell, _ in grouped.index]
    col_indices = [target_lookup[str(target)] for _, target in grouped.index]
    values = grouped.to_numpy(dtype=np.int64)
    source_matrix = sparse.csr_matrix((values, (row_indices, col_indices)),
                                      shape=(len(cell_ids), len(target_names)))
    estimated = len(cell_ids) * len(target_names) * 24 + 256 * 1024**2
    if estimated > memory_mib * 1024**2:
        raise ResourceLimit("Bruker CosMx source audit estimate exceeds declared memory_mib")

    labels = np.asarray(Image.open(labels_path))
    if labels.ndim != 2 or labels.dtype.kind not in "ui":
        raise ContractError("Bruker cell-label TIFF must be a two-dimensional integer label raster")
    source_ids = [str(value) for value in np.unique(labels) if value != 0]
    if set(source_ids) != set(cell_ids):
        raise ContractError("Bruker cell-label IDs differ from Cell_Stats IDs")
    area_by_id = {str(cell): int(np.count_nonzero(labels == int(cell))) for cell in cell_ids}
    for cell, area in zip(cell_ids, pd.to_numeric(stats["Area"], errors="coerce")):
        if area_by_id[cell] != area:
            raise ContractError("Bruker cell-label pixel area differs from Cell_Stats")
    imported = ad.read_h5ad(imported_path)
    try:
        expected_ids = [f"{config['dataset_id']}:{options['fov_id']}:{cell}" for cell in cell_ids]
        expected_coordinates = stats[["CenterX", "CenterY"]].apply(
            pd.to_numeric, errors="coerce").to_numpy(dtype=np.float64)
        if (not np.isfinite(expected_coordinates).all()
                or imported.obs_names.tolist() != expected_ids
                or imported.var_names.tolist() != target_names):
            raise ContractError("Bruker CosMx imported cell/target axes differ from source")
        if not np.array_equal(imported.obsm.get("spatial"), expected_coordinates):
            raise ContractError("Bruker CosMx imported local centroids differ from Cell_Stats")
        expected_obs = stats.copy()
        expected_obs["source_cell_id"] = cell_ids
        expected_obs.index = expected_ids
        if imported.obs.columns.tolist() != expected_obs.columns.tolist():
            raise ContractError("Bruker CosMx imported Cell_Stats columns differ from source")
        for column in expected_obs.columns:
            if column in {"CellId", "source_cell_id"}:
                matches = (imported.obs[column].astype(str).tolist()
                           == expected_obs[column].astype(str).tolist())
            else:
                actual = pd.to_numeric(imported.obs[column], errors="coerce").to_numpy(dtype=np.float64)
                source = pd.to_numeric(expected_obs[column], errors="coerce").to_numpy(dtype=np.float64)
                matches = np.isfinite(actual).all() and np.array_equal(actual, source)
            if not matches:
                raise ContractError(f"Bruker CosMx imported Cell_Stats field {column!r} differs from source")
        for start in range(0, len(cell_ids), 256):
            stop = min(start + 256, len(cell_ids))
            difference = sparse.csr_matrix(imported.X[start:stop]) - source_matrix[start:stop]
            if difference.nnz and np.any(difference.data != 0):
                raise ContractError("Bruker CosMx imported counts differ from aggregated raw calls")
        class_counts = calls["codeclass"].value_counts(dropna=False).to_dict()
        return {"status": "passed", "cells": len(cell_ids), "endogenous_targets": len(target_names),
                "exact_aggregated_counts": True, "complete_ordered_cell_and_target_axes": True,
                "exact_local_centroids": True, "exact_cell_stats_metadata": True,
                "all_label_ids_match_cell_stats": True,
                "all_label_areas_match_cell_stats": True, "unassigned_calls_retained_in_provenance": True,
                "unassigned_call_rows": int((calls["CellId"].astype(str) == "0").sum()),
                "call_rows_by_codeclass": {str(key): int(value) for key, value in class_counts.items()},
                "estimated_working_bytes": estimated, "memory_mib": memory_mib,
                "coordinate_scope": "FOV-local image pixel coordinates; global transform not applied",
                "claim": "raw-call aggregation, cell IDs, source centroids and label-ID areas audited; no global calibration, boundary-quality or mapping-accuracy claim"}
    finally:
        imported.file.close()
