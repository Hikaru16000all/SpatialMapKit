"""Source-faithful staging and audit for cell-by-gene MERFISH CSV exports."""
import csv
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
from scipy import sparse

from .errors import ContractError, ResourceLimit
from .matching import checked_ids
from .workflow import code_identity

_METADATA_COLUMNS = ("area", "position", "total_reads", "simpleClass", "x_um", "y_um")


def _read_sources(counts_path, genes_path):
    counts_path, genes_path = Path(counts_path), Path(genes_path)
    with counts_path.open("r", encoding="utf-8-sig", newline="") as stream:
        rows = csv.reader(stream)
        header = next(rows, None)
        if not header or len(header) < 10 or header[0] != "" or header[1] != "Unnamed: 0":
            raise ContractError("MERFISH counts CSV must retain its blank row index and Unnamed: 0 cell ID column")
        if tuple(header[-len(_METADATA_COLUMNS):]) != _METADATA_COLUMNS:
            raise ContractError("MERFISH counts CSV metadata columns/order differ from the declared cell-table schema")
        features = checked_ids(header[2:-len(_METADATA_COLUMNS)], "MERFISH count feature names")
        cell_ids, coordinates, matrix = [], [], []
        for line_number, row in enumerate(rows, start=2):
            if len(row) != len(header):
                raise ContractError(f"MERFISH counts CSV row {line_number} has {len(row)} fields; expected {len(header)}")
            if row[0] != row[1]:
                raise ContractError(f"MERFISH counts CSV row and cell ID indices disagree at line {line_number}")
            cell_ids.append(row[1])
            try:
                values = np.asarray([float(value) for value in row[2:2 + len(features)]], dtype=np.float64)
                xy = [float(row[-2]), float(row[-1])]
            except ValueError as exc:
                raise ContractError(f"MERFISH counts CSV has a nonnumeric count or coordinate at line {line_number}") from exc
            if (not np.isfinite(values).all() or (values < 0).any()
                    or not np.equal(values, np.floor(values)).all()):
                raise ContractError(f"MERFISH counts CSV has nonfinite, negative or noninteger counts at line {line_number}")
            if not np.isfinite(xy).all():
                raise ContractError(f"MERFISH counts CSV has nonfinite coordinates at line {line_number}")
            matrix.append(values.astype(np.int64))
            coordinates.append(xy)
    cell_ids = checked_ids(cell_ids, "MERFISH cell IDs")
    if not matrix:
        raise ContractError("MERFISH counts CSV has no cell rows")
    counts = np.vstack(matrix)
    coordinates = np.asarray(coordinates, dtype=np.float64)
    with genes_path.open("r", encoding="utf-8-sig", newline="") as stream:
        gene_rows = csv.reader(stream)
        gene_header = next(gene_rows, None)
        if gene_header != ["", "gene"]:
            raise ContractError("MERFISH gene-list CSV must have the columns '',gene")
        gene_names = []
        for line_number, row in enumerate(gene_rows, start=2):
            if len(row) != 2 or row[0] != str(line_number - 2) or not row[1]:
                raise ContractError(f"MERFISH gene-list row {line_number} has an invalid index/name pair")
            gene_names.append(row[1])
    gene_names = checked_ids(gene_names, "MERFISH gene-list names")
    if not set(gene_names).issubset(features):
        raise ContractError("MERFISH gene-list contains features absent from the count matrix")
    return cell_ids, features, counts, coordinates, gene_names


def _preflight_csv_memory(counts_path, memory_mib):
    if not isinstance(memory_mib, int) or isinstance(memory_mib, bool) or memory_mib <= 0:
        raise ContractError("memory_mib must be a positive integer")
    estimated = Path(counts_path).stat().st_size * 16 + 64 * 1024**2
    if estimated > memory_mib * 1024**2:
        raise ResourceLimit("MERFISH CSV memory estimate exceeds memory_mib; explicitly revise budget")
    return estimated


def stage_merfish_csv(counts_path, genes_path, output_path, *, dataset_id, export_version, memory_mib=512):
    """Convert a complete cell-by-gene CSV to H5AD without carrying label columns."""
    if not isinstance(dataset_id, str) or not dataset_id.strip() or not isinstance(export_version, str) or not export_version.strip():
        raise ContractError("dataset_id and a truthful source/export declaration are required")
    output_path = Path(output_path)
    if output_path.exists() or not output_path.parent.is_dir():
        raise ContractError("output must be new and its parent directory must exist")
    estimated = _preflight_csv_memory(counts_path, memory_mib)
    cell_ids, features, counts, coordinates, gene_names = _read_sources(counts_path, genes_path)
    gene_name_set = set(gene_names)
    missing_from_gene_list = [name for name in features if name not in gene_name_set]
    identity = code_identity()
    data = ad.AnnData(X=sparse.csr_matrix(counts),
        obs=pd.DataFrame(index=pd.Index(cell_ids, name="cell_id")),
        var=pd.DataFrame(index=pd.Index(features, name="gene_symbol")))
    data.obsm["spatial"] = coordinates
    data.uns["spatialmapkit_input"] = {
        "dataset_id": dataset_id, "platform": "merfish", "reader": "spatialmapkit_merfish_cell_by_gene_csv",
        "source_counts_filename": Path(counts_path).name, "source_gene_list_filename": Path(genes_path).name,
        "export_version": export_version, "spatial_unit": "cell", "coordinate_unit": "micrometer",
        "coordinate_system": "source_x_um_y_um", "source_coordinate_key": "spatial",
        "coordinate_calibration_status": "source_declared_not_independently_calibrated",
        "feature_id_source": "original count CSV gene-symbol columns",
        "gene_list_name_count": len(gene_names), "count_matrix_feature_count": len(features),
        "features_not_in_gene_list": missing_from_gene_list,
        "label_columns_excluded": ["simpleClass"], "source_software_version": "not_reported",
        "code_version": identity}
    data.write_h5ad(output_path)
    return {"status": "staged", "dataset_id": dataset_id, "spatial_unit": "cell",
        "cells": len(cell_ids), "features": len(features), "gene_list_features": len(gene_names),
        "features_not_in_gene_list": missing_from_gene_list,
        "coordinates": "source_x_um_y_um", "label_columns_excluded": ["simpleClass"],
        "source_counts_filename": Path(counts_path).name, "source_gene_list_filename": Path(genes_path).name,
        "code_version": identity, "estimated_working_bytes": estimated, "output": str(output_path)}


def audit_merfish_csv(counts_path, genes_path, imported_path, *, memory_mib=512, block_rows=256):
    """Compare every staged value, cell/feature ID and coordinate to source CSVs."""
    for name, value in (("memory_mib", memory_mib), ("block_rows", block_rows)):
        if not isinstance(value, int) or isinstance(value, bool) or value <= 0:
            raise ContractError(f"{name} must be a positive integer")
    estimated = _preflight_csv_memory(counts_path, memory_mib)
    cell_ids, features, counts, coordinates, gene_names = _read_sources(counts_path, genes_path)
    gene_name_set = set(gene_names)
    missing_from_gene_list = [name for name in features if name not in gene_name_set]
    imported = ad.read_h5ad(imported_path, backed="r")
    try:
        if tuple(imported.obs_names.tolist()) != cell_ids:
            raise ContractError("MERFISH imported cell IDs/order differ from source CSV")
        if tuple(imported.var_names.tolist()) != features:
            raise ContractError("MERFISH imported complete feature axis/order differs from source CSV")
        if "spatial" not in imported.obsm:
            raise ContractError("MERFISH imported coordinates are missing")
        observed_coordinates = np.asarray(imported.obsm["spatial"], dtype=np.float64)
        if not np.array_equal(observed_coordinates, coordinates):
            raise ContractError("MERFISH imported coordinates differ from source CSV")
        if "simpleClass" in imported.obs:
            raise ContractError("MERFISH source label column leaked into method input obs")
        for start in range(0, len(cell_ids), block_rows):
            stop = min(start + block_rows, len(cell_ids))
            observed = imported.X[start:stop]
            if sparse.issparse(observed):
                observed = observed.toarray()
            if not np.array_equal(np.asarray(observed), counts[start:stop]):
                raise ContractError(f"MERFISH imported measurements differ from source CSV at rows {start}:{stop}")
        metadata = imported.uns.get("spatialmapkit_input", {})
        identity = metadata.get("code_version", {})
        if (metadata.get("platform") != "merfish" or metadata.get("source_software_version") != "not_reported"
                or metadata.get("coordinate_calibration_status") != "source_declared_not_independently_calibrated"
                or metadata.get("source_counts_filename") != Path(counts_path).name
                or metadata.get("source_gene_list_filename") != Path(genes_path).name
                or not isinstance(identity, dict) or not identity.get("git_commit")):
            raise ContractError("MERFISH provenance disclosure is missing or inconsistent")
        identity = {
            "package_version": str(identity["package_version"]),
            "git_commit": str(identity["git_commit"]),
            "worktree_dirty": None if identity.get("worktree_dirty") is None else bool(identity["worktree_dirty"]),
            "dependencies": {str(name): str(version) for name, version in identity.get("dependencies", {}).items()},
        }
    finally:
        imported.file.close()
    return {"status": "passed", "cells": len(cell_ids), "features": len(features),
        "gene_list_features": len(gene_names), "features_not_in_gene_list": missing_from_gene_list,
        "exact_original_counts_and_axes": True, "coordinates_equal_source_x_um_y_um": True,
        "label_column_excluded": True, "software_version_reported_by_source": False,
        "source_counts_filename": Path(counts_path).name, "source_gene_list_filename": Path(genes_path).name,
        "code_version": identity,
        "coordinate_calibration_independently_verified": False,
        "estimated_working_bytes": estimated,
        "claim": "source CSV values and cell centroids preserved; not vendor export-version, segmentation-accuracy, or mapping-accuracy qualification"}
