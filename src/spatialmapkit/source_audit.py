"""Original-file value/axis audit for 10x HDF5 imports; no file hashes."""
from pathlib import Path
import gzip
import json

import anndata as ad
import h5py
import numpy as np
import pandas as pd
from scipy import sparse

from .errors import ContractError, ResourceLimit
from .matching import checked_ids


def audit_xenium_import(source_directory, imported_path, *, memory_gib=2, spatialdata_path=None):
    """Independently compare every original RNA value/ID and centroid, not a sampled check."""
    source = Path(source_directory)
    if not (source / "experiment.xenium").is_file() and (source / "cells.csv.gz").is_file():
        if spatialdata_path is not None:
            raise ContractError("Xenium cells.csv-only export has no source polygons to audit")
        return audit_xenium_cell_csv_import(source, imported_path, memory_gib=memory_gib)
    report = audit_10x_import(source / "cell_feature_matrix.h5", imported_path, memory_gib=memory_gib)
    imported = ad.read_h5ad(imported_path)
    metadata = pd.read_parquet(source / "cells.parquet", columns=["cell_id", "x_centroid", "y_centroid"])
    ids = [value.decode("utf-8") if isinstance(value, bytes) else str(value) for value in metadata["cell_id"]]
    if ids != imported.obs_names.tolist():
        raise ContractError("original Xenium metadata cell order differs from imported identities")
    coordinates = metadata[["x_centroid", "y_centroid"]].to_numpy()
    if not np.array_equal(coordinates, imported.obsm["spatial"]):
        raise ContractError("Xenium imported coordinates differ from original cell centroids")
    with h5py.File(source / "cell_feature_matrix.h5", "r") as handle:
        features = handle["matrix/features"]
        ids = features["id"].asstr()[:]
        kinds = features["feature_type"].asstr()[:]
        expected = ids[kinds == "Gene Expression"].tolist()
    if imported.var_names.tolist() != expected:
        raise ContractError("Xenium RNA feature order/coverage differs from original gene-expression axis")
    specs = json.loads((source / "experiment.xenium").read_text(encoding="utf-8"))
    boundaries = None
    if spatialdata_path is not None:
        from spatialdata import read_zarr
        boundaries = audit_xenium_boundaries(source, read_zarr(spatialdata_path))
    return dict(report, source_software_version=specs.get("analysis_sw_version"),
        coordinates_equal_original=True, all_original_rna_features_preserved=True,
        original_coordinate_unit="micrometer", pixel_size_micrometer_declared=specs.get("pixel_size"),
        calibration_status="source_declared_not_independently_calibrated", boundary_audit=boundaries)


def audit_xenium_cell_csv_import(source_directory, imported_path, *, memory_gib=2):
    """Audit a Xenium 10x HDF5 + cells.csv export without claiming unavailable geometry."""
    source = Path(source_directory)
    counts_path = source / "cell_feature_matrix.h5"
    cells_path = source / "cells.csv.gz"
    panel_path = source / "gene_panel.json.gz"
    imported = ad.read_h5ad(imported_path)
    try:
        with h5py.File(counts_path, "r") as handle:
            matrix = handle["matrix"]
            shape = tuple(int(value) for value in matrix["shape"][:])
            estimated = int(matrix["data"].size) * 64 + sum(shape) * 256 + 256 * 1024**2
        if estimated > memory_gib * 1024**3:
            raise ResourceLimit("Xenium source audit estimate exceeds declared memory budget")
        report = audit_10x_import(counts_path, imported_path, memory_gib=memory_gib)
        if report["features"] != report["original_features"]:
            raise ContractError("Xenium panel import must preserve the complete source feature axis, including controls")
        metadata = pd.read_csv(cells_path, compression="gzip",
                               usecols=["cell_id", "x_centroid", "y_centroid"])
        ids = metadata["cell_id"].astype(str).tolist()
        checked_ids(ids, "Xenium cells.csv cell IDs")
        if ids != imported.obs_names.tolist():
            raise ContractError("Xenium cells.csv cell order/coverage differs from imported identities")
        coordinates = metadata[["x_centroid", "y_centroid"]].to_numpy(dtype=float)
        if not np.isfinite(coordinates).all() or not np.array_equal(coordinates, imported.obsm["spatial"]):
            raise ContractError("Xenium imported coordinates differ from cells.csv centroids")
        with h5py.File(counts_path, "r") as handle:
            features = handle["matrix/features"]
            ids = features["id"].asstr()[:].tolist()
            kinds = features["feature_type"].asstr()[:].tolist()
            names = features["name"].asstr()[:].tolist()
        if imported.var_names.tolist() != ids:
            raise ContractError("Xenium imported complete feature IDs/order differ from source HDF5")
        feature_type_column = "feature_type" if "feature_type" in imported.var else "feature_types"
        if feature_type_column not in imported.var:
            raise ContractError("Xenium import lacks source feature-type annotations")
        observed_kinds = imported.var[feature_type_column].astype(str).tolist()
        if observed_kinds and isinstance(imported.var[feature_type_column].iloc[0], (list, tuple, np.ndarray)):
            observed_kinds = [value[0] if len(value) == 1 else list(value) for value in imported.var[feature_type_column]]
        if observed_kinds != kinds:
            raise ContractError("Xenium imported feature-type annotations differ from source HDF5")
        name_column = "feature_name" if "feature_name" in imported.var else "gene_symbols"
        if name_column not in imported.var or imported.var[name_column].astype(str).tolist() != names:
            raise ContractError("Xenium imported feature names differ from source HDF5")
        panel = None
        if panel_path.is_file():
            with gzip.open(panel_path, "rt", encoding="utf-8") as stream:
                panel = json.load(stream)
        return dict(report, all_original_features_preserved=True,
            complete_feature_type_and_name_annotations=True, coordinates_equal_original=True,
            original_coordinate_unit="micrometer", export_version="not_recorded_in_supplied_assets",
            panel_metadata_present=panel is not None,
            segmentation_geometry_present=False,
            estimated_working_bytes=estimated, memory_gib=memory_gib,
            claim="exact HDF5 matrix, complete ordered feature/barcode axes and cells.csv centroids; no polygons, masks, images, export-version or segmentation-accuracy claim")
    finally:
        imported.file.close()


def audit_xenium_gene_panel(source_directory, imported_path, *, memory_gib=2):
    """Audit complete RNA axis and, when supplied, source cells.csv centroids."""
    source = Path(source_directory)
    imported = ad.read_h5ad(imported_path)
    try:
        with h5py.File(source / "cell_feature_matrix.h5", "r") as handle:
            kinds = handle["matrix/features/feature_type"].asstr()[:]
            gene_ids = handle["matrix/features/id"].asstr()[:][kinds == "Gene Expression"].tolist()
            expected_total = int(handle["matrix/features/id"].shape[0])
        if imported.var_names.tolist() != gene_ids:
            raise ContractError("Xenium import must preserve every ordered Gene Expression ID")
        report = audit_10x_import(source / "cell_feature_matrix.h5", imported_path, memory_gib=memory_gib)
        if report["original_features"] != expected_total:
            raise ContractError("Xenium source HDF5 feature axis changed during audit")
        metadata = pd.read_csv(source / "cells.csv.gz", compression="gzip",
                               usecols=["cell_id", "x_centroid", "y_centroid"])
        ids = metadata["cell_id"].astype(str).tolist()
        if ids != imported.obs_names.tolist():
            raise ContractError("Xenium cells.csv cell order/coverage differs from imported identities")
        coordinates = metadata[["x_centroid", "y_centroid"]].to_numpy(dtype=float)
        coordinates_present = "spatial" in imported.obsm
        if coordinates_present and not np.array_equal(coordinates, imported.obsm["spatial"]):
            raise ContractError("Xenium imported coordinates differ from cells.csv centroids")
        return dict(report, all_gene_expression_features_preserved=True,
            excluded_non_gene_features=expected_total-len(gene_ids),
            coordinates_equal_original=coordinates_present, original_coordinate_unit="micrometer",
            coordinate_calibration_status=("source_metadata_centroids_preserved; independent calibration unavailable" if coordinates_present else "cells.csv comparison only; coordinates absent from imported reference"),
            export_version="not_recorded_in_supplied_assets",
            segmentation_geometry_present=False,
            claim="exact HDF5 RNA values and complete ordered RNA feature IDs/barcodes; non-gene controls excluded explicitly; source cell-table coordinates verified only when present; no geometry or biological-accuracy claim")
    finally:
        imported.file.close()


def audit_xenium_boundaries(source_directory, sdata):
    """Compare all original single-cell polygon vertices and their saved physical transform."""
    from spatialdata.models import TableModel
    from spatialdata.transformations import get_transformation
    source = Path(source_directory)
    specs = json.loads((source / "experiment.xenium").read_text(encoding="utf-8"))
    scale = specs.get("pixel_size")
    if not isinstance(scale, (int, float)) or not np.isfinite(scale) or scale <= 0:
        raise ContractError("invalid source Xenium pixel size")
    reports = {}
    for name in ("cell_boundaries", "nucleus_boundaries"):
        if name not in sdata.shapes:
            raise ContractError(f"saved source boundary element missing: {name}")
        frame = pd.read_parquet(source / f"{name}.parquet", columns=["cell_id", "vertex_x", "vertex_y"])
        ids = np.asarray([v.decode("utf-8") if isinstance(v, bytes) else str(v) for v in frame["cell_id"]])
        coordinates = frame[["vertex_x", "vertex_y"]].to_numpy(dtype=float)
        starts = np.flatnonzero(np.r_[True, ids[1:] != ids[:-1]])
        ends = np.r_[starts[1:], len(ids)]
        source_ids = checked_ids(ids[starts].tolist(), f"source {name} polygon IDs")
        shapes = sdata.shapes[name]
        shape_ids = checked_ids(shapes.index.tolist(), f"saved {name} polygon IDs")
        if set(source_ids) != set(shape_ids):
            raise ContractError(f"saved {name} identities differ from source polygons")
        for identifier, start, end in zip(source_ids, starts, ends):
            expected = coordinates[start:end]
            if len(expected) < 3:
                raise ContractError("source polygon has fewer than three vertices")
            if not np.array_equal(expected[0], expected[-1]):
                expected = np.vstack([expected, expected[0]])
            geometry = shapes.loc[identifier, "geometry"]
            if (geometry.geom_type != "Polygon" or len(geometry.interiors)
                    or not np.array_equal(np.asarray(geometry.exterior.coords), expected)):
                raise ContractError(f"saved {name} vertices differ from original polygon {identifier}")
        transform = get_transformation(shapes, to_coordinate_system="global")
        matrix = transform.to_affine_matrix(input_axes=("x", "y"), output_axes=("x", "y"))
        if not np.array_equal(matrix, np.diag([1 / scale, 1 / scale, 1])):
            raise ContractError(f"saved {name} global transform differs from source pixel size")
        reports[name] = {"polygons": len(source_ids), "exact_original_vertices_and_ids": True,
                         "source_micrometer_to_global_pixel_transform": True,
                         "invalid_source_polygons_retained": int((~shapes.geometry.is_valid).sum())}
    if len(sdata.tables) != 1:
        raise ContractError("boundary annotation audit requires an unambiguous cell table")
    table = next(iter(sdata.tables.values()))
    attrs = table.uns[TableModel.ATTRS_KEY]
    regions = attrs[TableModel.REGION_KEY]
    if regions not in ("cell_boundaries", ["cell_boundaries"]):
        raise ContractError("saved table does not annotate retained cell polygons")
    if attrs[TableModel.INSTANCE_KEY] != "cell_id" or set(table.obs["cell_id"]) != set(sdata.shapes["cell_boundaries"].index):
        raise ContractError("saved table/polygon association lacks complete cell ID agreement")
    return {"status": "passed", "elements": reports, "saved_table_cell_polygon_association": True,
            "claim": "exact source geometry and metadata preservation; not independent segmentation accuracy"}


def audit_mapping_transfer(reference_path, selected_path, *, block_features=128, memory_mib=512):
    """Compare every selected reference measurement to its original row by stable IDs."""
    for name, value in (("block_features", block_features), ("memory_mib", memory_mib)):
        if not isinstance(value, int) or isinstance(value, bool) or value <= 0:
            raise ContractError(f"{name} must be a positive integer")
    reference = ad.read_h5ad(reference_path, backed="r")
    try:
        selected = ad.read_h5ad(selected_path, backed="r")
        try:
            reference_ids = checked_ids(reference.obs_names.tolist(), "reference IDs")
            selected_reference_ids = checked_ids(
                selected.obs["reference_id"].tolist() if "reference_id" in selected.obs else [],
                "selected reference IDs")
            transfer = selected.uns.get("spatialmapkit_transfer", {})
            raw_spatial_ids = selected.obs["spatial_id"].tolist() if "spatial_id" in selected.obs else []
            if transfer.get("task") == "spot_capacity":
                if not raw_spatial_ids or any(not isinstance(value, str) or not value.strip()
                                              for value in raw_spatial_ids):
                    raise ContractError("selected transfer requires nonempty assigned spot IDs")
                selected_spatial_ids = tuple(raw_spatial_ids)
                declared_spots = transfer.get("expected_spatial_ids")
                if declared_spots is not None and not set(selected_spatial_ids).issubset(
                        checked_ids(declared_spots, "declared spot IDs")):
                    raise ContractError("assigned spot IDs are absent from declared spot axis")
            else:
                selected_spatial_ids = checked_ids(raw_spatial_ids, "selected spatial IDs")
            reference_features = checked_ids(reference.var_names.tolist(), "reference features")
            selected_features = checked_ids(selected.var_names.tolist(), "selected features")
            if (not selected_reference_ids or not selected_spatial_ids
                    or len(selected_reference_ids) != len(selected_spatial_ids)
                    or len(selected_reference_ids) != selected.n_obs):
                raise ContractError("selected transfer requires complete reference_id and spatial_id axes")
            if len(reference_features) != len(selected_features) or set(reference_features) != set(selected_features):
                raise ContractError("selected transfer must retain the complete reference feature axis")
            if (bool(transfer.get("generated_values", True))
                    or transfer.get("value_semantics") != "selected_original_measurements"):
                raise ContractError("selected transfer lacks original-measurement provenance")
            row_lookup = {identifier: index for index, identifier in enumerate(reference_ids)}
            missing = [identifier for identifier in selected_reference_ids if identifier not in row_lookup]
            if missing:
                raise ContractError(f"selected transfer references {len(missing)} unknown reference IDs")
            column_lookup = {feature: index for index, feature in enumerate(reference_features)}
            reference_rows = [row_lookup[identifier] for identifier in selected_reference_ids]
            reference_columns = [column_lookup[feature] for feature in selected_features]
            row_span_bytes = len(selected_reference_ids) * len(selected_features) * 32
            block_bytes = len(selected_reference_ids) * min(block_features, len(selected_features)) * 64
            estimated = row_span_bytes + block_bytes + 64 * 1024**2
            if estimated > memory_mib * 1024**2:
                raise ResourceLimit("transfer audit estimate exceeds declared memory_mib; explicitly revise budget")
            row_order = np.argsort(reference_rows)
            sorted_reference_rows = np.asarray(reference_rows, dtype=np.int64)[row_order]
            inverse_row_order = np.argsort(row_order)
            original_rows = reference.X[sorted_reference_rows, :][inverse_row_order, :]
            for start in range(0, len(selected_features), block_features):
                stop = min(start + block_features, len(selected_features))
                columns = reference_columns[start:stop]
                expected = original_rows[:, columns]
                observed = selected.X[:, start:stop]
                expected = expected.toarray() if sparse.issparse(expected) else np.asarray(expected)
                observed = observed.toarray() if sparse.issparse(observed) else np.asarray(observed)
                if not np.isfinite(expected).all() or not np.isfinite(observed).all():
                    raise ContractError("selected transfer contains nonfinite measured values")
                mismatch = np.argwhere(expected != observed)
                if len(mismatch):
                    row, column = mismatch[0]
                    raise ContractError(
                        f"selected measured value differs for spatial_id={selected_spatial_ids[row]} "
                        f"reference_id={selected_reference_ids[row]} feature={selected_features[start + column]}")
            return {"status": "passed", "reference": str(Path(reference_path).resolve()),
                "selected": str(Path(selected_path).resolve()), "selected_cells": len(selected_reference_ids),
                "task": transfer.get("task", "cell_unique"),
                "reference_features": len(selected_features), "exact_original_values": True,
                "complete_reference_and_feature_id_alignment": True,
                "estimated_working_bytes": estimated, "memory_mib": memory_mib,
                "block_features": block_features,
                "claim": "every selected measurement exactly equals its original reference row by stable IDs; not mapping accuracy"}
        finally:
            selected.file.close()
    finally:
        reference.file.close()


def audit_10x_import(counts_path, imported_path, *, positions_path=None, memory_gib=2):
    imported = ad.read_h5ad(imported_path)
    estimated = 0
    with h5py.File(counts_path, "r") as handle:
        matrix = handle["matrix"]
        estimated = sum(matrix[key].size * matrix[key].dtype.itemsize for key in ("data", "indices", "indptr")) * 5
        if positions_path is not None:
            positions_path = Path(positions_path)
            estimated += positions_path.stat().st_size * (10 if positions_path.suffix.lower() == ".parquet" else 2)
        if estimated > memory_gib * 1024**3:
            raise ResourceLimit("original-file audit exceeds declared memory budget")
        original = sparse.csc_matrix((matrix["data"][:], matrix["indices"][:], matrix["indptr"][:]),
                                     shape=tuple(matrix["shape"][:])).T.tocsr()
        barcodes = matrix["barcodes"].asstr()[:].tolist()
        features = matrix["features"]["id"].asstr()[:].tolist()
        checked_ids(barcodes, "original barcodes")
        checked_ids(features, "original feature IDs")
        software = handle.attrs.get("software_version", "not_recorded")
        if isinstance(software, bytes):
            software = software.decode("utf-8")
    rows, columns = {v: i for i, v in enumerate(barcodes)}, {v: i for i, v in enumerate(features)}
    if imported.obs_names.tolist() != barcodes:
        raise ContractError("imported observation order/coverage differs from original filtered matrix")
    if any(v not in columns for v in imported.var_names):
        raise ContractError("imported features do not use original stable feature IDs")
    selected = original[:, [columns[v] for v in imported.var_names]]
    difference = selected - sparse.csr_matrix(imported.X)
    if difference.nnz and np.any(difference.data != 0):
        raise ContractError("imported measurement values differ from original counts")
    coordinate_match = None
    if positions_path is not None:
        if positions_path.suffix.lower() == ".parquet":
            positions = pd.read_parquet(positions_path,
                columns=["barcode", "pxl_col_in_fullres", "pxl_row_in_fullres"])
            positions = positions[positions["barcode"].isin(barcodes)]
            if positions["barcode"].duplicated().any() or set(positions["barcode"]) != set(barcodes):
                raise ContractError("original Parquet positions do not cover filtered barcodes exactly once")
            coordinates = positions.set_index("barcode").loc[barcodes,
                ["pxl_col_in_fullres", "pxl_row_in_fullres"]].to_numpy(dtype=float)
        else:
            positions = pd.read_csv(positions_path, header=None, index_col=0)
            if str(positions.index[0]) == "barcode":
                positions = pd.read_csv(positions_path, header=0, index_col=0)
                positions = positions[["in_tissue", "array_row", "array_col", "pxl_row_in_fullres", "pxl_col_in_fullres"]]
            coordinates = positions.loc[barcodes].iloc[:, [4, 3]].to_numpy(dtype=float)
        coordinate_match = np.array_equal(coordinates, imported.obsm["spatial"])
        if not coordinate_match:
            raise ContractError("imported x/y coordinates differ from original positions")
    return {"status": "passed", "source": str(Path(counts_path).resolve()),
        "imported": str(Path(imported_path).resolve()), "source_software_version": str(software),
        "observations": imported.n_obs, "features": imported.n_vars, "original_features": len(features),
        "all_original_observations_preserved": True, "exact_original_values": True,
        "original_feature_ids": True, "coordinates_equal_original": coordinate_match,
        "claim": "source-value/ID/coordinate preservation; not biological correctness or segmentation accuracy"}


def audit_h5ad_import(source_path, imported_path, *, memory_mib=512, block_rows=256,
                      coordinate_file=None, coordinate_id_column=None, coordinate_columns=None):
    """Compare a generic H5AD import to its declared source, without loading the full matrix."""
    if coordinate_file is None and (coordinate_id_column is not None or coordinate_columns is not None):
        raise ContractError("coordinate sidecar audit requires coordinate_file")
    if coordinate_file is not None and (
            not isinstance(coordinate_id_column, str) or not coordinate_id_column.strip()
            or not isinstance(coordinate_columns, list) or len(coordinate_columns) not in {2, 3}
            or any(not isinstance(column, str) or not column.strip() for column in coordinate_columns)
            or len(set(coordinate_columns)) != len(coordinate_columns)
            or coordinate_id_column in coordinate_columns):
        raise ContractError("coordinate sidecar audit requires an ID column and two or three unique coordinate columns")
    for name, value in (("memory_mib", memory_mib), ("block_rows", block_rows)):
        if not isinstance(value, int) or isinstance(value, bool) or value <= 0:
            raise ContractError(f"{name} must be a positive integer")
    source = ad.read_h5ad(source_path, backed="r")
    try:
        imported = ad.read_h5ad(imported_path, backed="r")
        try:
            if source.shape != imported.shape or source.n_obs < 1 or source.n_vars < 1:
                raise ContractError("source and imported H5AD axes must have the same nonempty shape")
            if source.X is None or imported.X is None:
                raise ContractError("source and imported H5AD matrices are required")
            source_obs = checked_ids(source.obs_names.tolist(), "source H5AD observations")
            imported_obs = checked_ids(imported.obs_names.tolist(), "imported H5AD observations")
            if source_obs != imported_obs:
                raise ContractError("imported observation order/coverage differs from source H5AD")
            metadata = imported.uns.get("spatialmapkit_input")
            if not isinstance(metadata, dict):
                raise ContractError("imported H5AD lacks SpatialMapKit input provenance")
            feature_source = metadata.get("feature_id_source", "reader_index")
            if feature_source == "reader_index":
                expected_features = checked_ids(source.var_names.tolist(), "source H5AD features")
            else:
                if feature_source not in source.var or source.var[feature_source].isna().any():
                    raise ContractError("declared source stable feature ID column is absent or undefined")
                expected_features = checked_ids(source.var[feature_source].tolist(), "source stable feature IDs")
            imported_features = checked_ids(imported.var_names.tolist(), "imported H5AD features")
            if imported_features != expected_features:
                raise ContractError("imported feature order/coverage differs from source H5AD")
            coordinate_key = metadata.get("source_coordinate_key")
            if "spatial" not in imported.obsm:
                raise ContractError("imported spatial coordinates are missing")
            if coordinate_file is None:
                if not isinstance(coordinate_key, str) or coordinate_key not in source.obsm:
                    raise ContractError("declared source spatial coordinates are missing")
                source_coordinates = np.asarray(source.obsm[coordinate_key])
                coordinate_source = str(Path(source_path).resolve())
            else:
                if (coordinate_id_column is None or coordinate_columns is None
                        or len(coordinate_columns) not in {2, 3}):
                    raise ContractError("coordinate sidecar audit requires an ID column and two or three coordinate columns")
                coordinate_table = pd.read_csv(coordinate_file)
                if (coordinate_id_column not in coordinate_table
                        or set(coordinate_columns) - set(coordinate_table.columns)):
                    raise ContractError("coordinate sidecar audit lacks a declared ID or coordinate column")
                coordinate_ids = checked_ids(coordinate_table[coordinate_id_column].tolist(), "coordinate sidecar IDs")
                if set(coordinate_ids) != set(source_obs):
                    raise ContractError("coordinate sidecar ID set must exactly match source H5AD observations")
                try:
                    source_coordinates = coordinate_table.set_index(coordinate_id_column).loc[
                        source_obs, coordinate_columns].to_numpy(dtype=float)
                except (TypeError, ValueError) as exc:
                    raise ContractError("coordinate sidecar values must be numeric") from exc
                coordinate_source = str(Path(coordinate_file).resolve())
            imported_coordinates = np.asarray(imported.obsm["spatial"])
            if (source_coordinates.shape != imported_coordinates.shape
                    or not np.isfinite(source_coordinates).all() or not np.isfinite(imported_coordinates).all()
                    or not np.array_equal(source_coordinates, imported_coordinates)):
                raise ContractError("imported coordinates differ from declared source coordinates")
            rows = min(block_rows, source.n_obs)
            # Dense blocks plus sparse conversion/index overhead for both matrices.
            estimated = rows * source.n_vars * 32 + source.n_obs * 64 + source.n_vars * 128 + 64 * 1024**2
            if estimated > memory_mib * 1024**2:
                raise ResourceLimit("H5AD import audit estimate exceeds memory_mib; explicitly revise budget")
            for start in range(0, source.n_obs, block_rows):
                stop = min(start + block_rows, source.n_obs)
                expected = source.X[start:stop, :]
                observed = imported.X[start:stop, :]
                if sparse.issparse(expected) or sparse.issparse(observed):
                    difference = sparse.csr_matrix(expected) - sparse.csr_matrix(observed)
                    difference.eliminate_zeros()
                    if difference.nnz and np.any(difference.data != 0):
                        raise ContractError(f"imported H5AD measurement values differ from source rows {start}:{stop}")
                elif not np.array_equal(np.asarray(expected), np.asarray(observed)):
                    raise ContractError(f"imported H5AD measurement values differ from source rows {start}:{stop}")
            return {"status": "passed", "source": str(Path(source_path).resolve()),
                "imported": str(Path(imported_path).resolve()), "observations": source.n_obs,
                "features": source.n_vars, "spatial_coordinate_key": coordinate_key,
                "coordinate_source": coordinate_source,
                "exact_original_values": True, "complete_observation_and_feature_axes": True,
                "coordinates_equal_original": True, "estimated_working_bytes": estimated,
                "memory_mib": memory_mib, "block_rows": block_rows,
                "claim": "exact processed H5AD matrix, ID axes and coordinates preserved; does not verify native platform export provenance or biological correctness"}
        finally:
            imported.file.close()
    finally:
        source.file.close()
