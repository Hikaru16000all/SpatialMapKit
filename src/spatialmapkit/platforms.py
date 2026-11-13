"""Versioned platform ingestion with explicit spatial/feature semantics."""
from importlib.metadata import version
import json
from pathlib import Path
import time

import anndata as ad
import numpy as np
from scipy import sparse

from .errors import ContractError
from .matching import checked_ids
from .resources import Budget, preflight
from .workflow import code_identity, write_json

READER_VERSION = "0.7.1"
READER_OPTIONS = {
    "visium": {"counts_file", "tissue_positions_file", "scalefactors_file", "fullres_image_file"},
    "visium_hd": {"bin_size", "load_segmentations_only", "load_nucleus_segmentations", "load_all_images", "fullres_image_file", "filtered_counts_file", "gex_only"},
    "xenium": {"cells_boundaries", "nucleus_boundaries", "cells_as_circles", "cells_labels", "nucleus_labels", "transcripts", "morphology_mip", "morphology_focus", "aligned_images", "cells_table", "gex_only"},
    "cosmx": {"transcripts", "cell_table_only", "expression_file", "metadata_file",
              "fov_column", "cell_id_column", "coordinate_x_column", "coordinate_y_column",
              "unmatched_policy", "duplicate_policy", "exclude_feature_columns"},
    "merscope": {"z_layers", "region_name", "slide_name", "transcripts", "cells_boundaries", "cells_table", "mosaic_images"},
    "stereoseq": {"read_square_bin", "optional_tif"},
    "generic_h5ad": set(), "generic_spatial_tsv": set(), "spatialdata": set(),
}


def load_import_config(path):
    path = Path(path).resolve()
    config = json.loads(path.read_text(encoding="utf-8"))
    required = {"schema_version", "platform", "source", "output", "dataset_id", "export_version",
                "spatial_unit", "coordinate_unit", "coordinate_system", "estimated_memory_gib"}
    allowed = required | {"reader_options", "coordinate_key", "coordinate_file", "coordinate_id_column",
        "coordinate_columns", "coordinate_archive", "coordinate_member", "table_key",
        "feature_id_column", "save_spatialdata", "budget"}
    if not isinstance(config, dict) or not required <= set(config) or set(config) - allowed:
        raise ContractError("platform import config has missing or unknown fields")
    if config["schema_version"] != 1 or config["platform"] not in READER_OPTIONS:
        raise ContractError("unsupported platform/schema")
    for key in ("dataset_id", "export_version", "coordinate_system"):
        if not isinstance(config[key], str) or not config[key].strip():
            raise ContractError(f"explicit {key} required")
    if config["spatial_unit"] not in {"cell", "spot", "bin"}:
        raise ContractError("spatial_unit must explicitly be cell, spot or bin")
    if config["coordinate_unit"] not in {"micrometer", "pixel", "source_unit"}:
        raise ContractError("coordinate_unit must be micrometer, pixel or source_unit")
    expected = {"visium": "spot", "xenium": "cell", "cosmx": "cell", "merscope": "cell", "stereoseq": "cell"}
    if config["platform"] in expected and config["spatial_unit"] != expected[config["platform"]]:
        raise ContractError("spatial unit does not match this native reader's table semantics")
    options = config.get("reader_options", {})
    if not isinstance(options, dict) or set(options) - READER_OPTIONS[config["platform"]]:
        raise ContractError("unsupported reader options")
    table_only = options.get("cell_table_only", False)
    if not isinstance(table_only, bool) or (table_only and config["platform"] != "cosmx"):
        raise ContractError("cell_table_only is a boolean option available only for CosMx")
    if table_only:
        if "transcripts" in options:
            raise ContractError("CosMx cell-table-only imports do not ingest transcript-point tables")
        if config.get("save_spatialdata", False):
            raise ContractError("CosMx cell-table-only imports cannot claim/save a complete SpatialData package")
        config["save_spatialdata"] = False
    if config["platform"] == "visium_hd":
        expected_hd = "cell" if options.get("load_segmentations_only", False) else "bin"
        if config["spatial_unit"] != expected_hd:
            raise ContractError("HD spatial_unit must match segmented-cell versus binned reader mode")
        options.setdefault("load_segmentations_only", False)
    for key in ("source", "output"):
        if not isinstance(config[key], str) or not config[key]:
            raise ContractError("source/output paths required")
        config[key] = str((path.parent / config[key]).resolve())
    # Path-valued reader overrides resolve relative to the source directory.
    for key in {"fullres_image_file", "tissue_positions_file", "scalefactors_file",
                "expression_file", "metadata_file"} & set(options):
        if not isinstance(options[key], str) or not options[key]:
            raise ContractError(f"reader option {key} must be a nonempty relative path")
        options[key] = str((Path(config["source"]) / options[key]).resolve())
    sidecar_keys = {"coordinate_file", "coordinate_id_column", "coordinate_columns"}
    archive_keys = {"coordinate_archive", "coordinate_member"}
    if config["platform"] == "generic_spatial_tsv":
        position_keys = archive_keys | {"coordinate_id_column", "coordinate_columns"}
        if not position_keys <= set(config) or "coordinate_file" in config:
            raise ContractError("generic_spatial_tsv requires a positions archive/member, barcode ID and coordinate columns")
        if config["coordinate_id_column"] != "barcode":
            raise ContractError("10x positions archive uses the exact stable ID column 'barcode'")
        if not isinstance(config["coordinate_archive"], str) or not config["coordinate_archive"]:
            raise ContractError("coordinate_archive must be a nonempty path")
        archive_path = Path(config["coordinate_archive"])
        if not archive_path.is_absolute():
            archive_path = Path(config["source"]).resolve().parent / archive_path
        config["coordinate_archive"] = str(archive_path.resolve())
        member = config["coordinate_member"]
        if (not isinstance(member, str) or not member.strip()
                or Path(member).is_absolute() or ".." in Path(member).parts):
            raise ContractError("coordinate_member must be an exact safe archive member path")
        columns = config["coordinate_columns"]
        if (not isinstance(columns, list) or len(columns) != 2
                or len(set(columns)) != 2
                or any(column not in {"pxl_col_in_fullres", "pxl_row_in_fullres",
                                      "array_col", "array_row"} for column in columns)):
            raise ContractError("coordinate_columns must select two supported 10x positions fields")
        if config["coordinate_unit"] != "pixel" and set(columns) & {
                "pxl_col_in_fullres", "pxl_row_in_fullres"}:
            raise ContractError("full-resolution pixel positions require coordinate_unit='pixel'")
    elif archive_keys & set(config):
        raise ContractError("coordinate archives are supported only for generic_spatial_tsv imports")
    elif sidecar_keys & set(config):
        if not sidecar_keys <= set(config):
            raise ContractError("coordinate sidecar requires file, ID column and coordinate columns")
        if config["platform"] != "generic_h5ad":
            raise ContractError("coordinate sidecar is currently supported only for generic_h5ad imports")
        if not isinstance(config["coordinate_file"], str) or not config["coordinate_file"]:
            raise ContractError("coordinate_file must be a nonempty relative path")
        source_parent = Path(config["source"]).resolve().parent
        coordinate_path = Path(config["coordinate_file"])
        if not coordinate_path.is_absolute():
            coordinate_path = source_parent / coordinate_path
        coordinate_path = coordinate_path.resolve()
        if source_parent not in coordinate_path.parents:
            raise ContractError("coordinate_file must resolve under the source H5AD directory")
        config["coordinate_file"] = str(coordinate_path)
        if not isinstance(config["coordinate_id_column"], str) or not config["coordinate_id_column"].strip():
            raise ContractError("coordinate_id_column must be a nonempty string")
        columns = config["coordinate_columns"]
        if (not isinstance(columns, list) or len(columns) not in {2, 3}
                or any(not isinstance(column, str) or not column.strip() for column in columns)
                or len(set(columns)) != len(columns) or config["coordinate_id_column"] in columns):
            raise ContractError("coordinate_columns must contain two or three unique column names")
    coordinate_key = config.get("coordinate_key", "global" if config["platform"] == "cosmx" else "spatial")
    if not isinstance(coordinate_key, str) or not coordinate_key.strip():
        raise ContractError("coordinate_key must be a nonempty string")
    if "counts_file" in options and Path(options["counts_file"]).is_absolute():
        # Upstream Visium interpolates this argument into a regex; Windows '\\'
        # would be interpreted as escapes/backreferences. Forward slashes refer
        # to the same file without altering upstream expression or geometry.
        options["counts_file"] = Path(options["counts_file"]).as_posix()
    config["reader_options"] = options
    estimate = config["estimated_memory_gib"]
    if not isinstance(estimate, (int, float)) or isinstance(estimate, bool) or not np.isfinite(estimate) or estimate <= 0:
        raise ContractError("estimated_memory_gib must be finite and positive")
    if not isinstance(config.get("save_spatialdata", True), bool):
        raise ContractError("save_spatialdata must be boolean")
    Budget(**config.get("budget", {}))
    return config


def inspect_import(config):
    source = Path(config["source"])
    output = Path(config["output"])
    if not source.exists() or output.exists() or not output.parent.is_dir():
        raise ContractError("source must exist and output must be new with an existing parent")
    if "coordinate_file" in config and not Path(config["coordinate_file"]).is_file():
        raise ContractError("declared coordinate sidecar must exist")
    if "coordinate_archive" in config and not Path(config["coordinate_archive"]).is_file():
        raise ContractError("declared coordinate archive must exist")
    table_only = config["platform"] == "cosmx" and config.get("reader_options", {}).get("cell_table_only", False)
    if (config["platform"] not in {"generic_h5ad", "generic_spatial_tsv", "spatialdata"} and not table_only
            and version("spatialdata-io") != READER_VERSION):
        raise ContractError(f"native platform readers require spatialdata-io=={READER_VERSION}")
    report = preflight(int(config["estimated_memory_gib"] * 1024**3), Budget(**config.get("budget", {})), output.parent)
    details = {}
    if config["platform"] == "generic_spatial_tsv":
        from .spatial_tsv import inspect_spatial_tsv
        details = inspect_spatial_tsv(config)
    return dict(report, platform=config["platform"], export_version=config["export_version"],
                coordinate_unit_declared=config["coordinate_unit"], coordinate_calibration_verified=False,
                **details)


def canonical_table(table, config):
    if not isinstance(table, ad.AnnData):
        raise ContractError("selected table must be an AnnData matrix")
    result = table.copy()
    checked_ids(result.obs_names.tolist(), "platform observations")
    if result.X is None:
        raise ContractError("platform table lacks an expression matrix")
    payload = result.X.data if sparse.issparse(result.X) else np.asarray(result.X)
    if not np.isfinite(payload).all() or (payload < 0).any():
        raise ContractError("platform measurements must be finite/nonnegative; no clipping applied")
    feature_column = config.get("feature_id_column")
    if feature_column is None and "gene_ids" in result.var:
        feature_column = "gene_ids"
    original_names = result.var_names.tolist()
    if feature_column is not None:
        if feature_column not in result.var or result.var[feature_column].isna().any():
            raise ContractError("selected stable feature ID column is missing/undefined")
        features = result.var[feature_column].tolist()
        checked_ids(features, "stable feature IDs")
        result.var["reader_feature_name"] = original_names
        result.var_names = features
    checked_ids(result.var_names.tolist(), "platform features")
    key = config.get("coordinate_key", "global" if config["platform"] == "cosmx" else "spatial")
    if key not in result.obsm:
        raise ContractError(f"explicit coordinate representation {key!r} missing")
    coordinates = np.asarray(result.obsm[key], dtype=float)
    if coordinates.shape not in {(result.n_obs, 2), (result.n_obs, 3)} or not np.isfinite(coordinates).all():
        raise ContractError("coordinates must be finite aligned x,y[,z] vectors")
    result.obsm["spatial"] = coordinates.copy()
    table_only = config["platform"] == "cosmx" and config.get("reader_options", {}).get("cell_table_only", False)
    result.uns["spatialmapkit_input"] = {
        "dataset_id": config["dataset_id"], "platform": config["platform"], "export_version": config["export_version"],
        "spatial_unit": config["spatial_unit"], "coordinate_unit": config["coordinate_unit"],
        "coordinate_system": config["coordinate_system"], "source_coordinate_key": key,
        "coordinate_calibration_status": "declared_not_independently_verified",
        "feature_id_source": feature_column or "reader_index", "source": config["source"],
        "segmentation_provenance": "source_provided" if config["spatial_unit"] == "cell" else "not_cell_segmented",
        "reader_version": ("spatialmapkit_cosmx_cell_csv_v1" if table_only else
            READER_VERSION if config["platform"] in READER_OPTIONS and config["platform"] not in {"generic_h5ad", "spatialdata"} else "not_used"),
    }
    if "coordinate_file" in config:
        result.uns["spatialmapkit_input"]["coordinate_source_adapter"] = {
            "file": config["coordinate_file"], "id_column": config["coordinate_id_column"],
            "coordinate_columns": config["coordinate_columns"], "join": "exact_id_set_then_reorder_to_observations"}
    return result


def link_xenium_boundaries(sdata, table_key):
    """Repair a native annotation target only after full source-cell identity agreement."""
    from spatialdata.models import TableModel
    table = sdata.tables[table_key]
    attrs = table.uns.get(TableModel.ATTRS_KEY, {})
    original = attrs.get(TableModel.REGION_KEY)
    if original not in ("cell_labels", ["cell_labels"]) or "cell_labels" in sdata.labels:
        return {"changed": False, "reason": "native target retained"}
    if "cell_boundaries" not in sdata.shapes:
        return {"changed": False, "reason": "cell polygons not loaded; native missing target retained"}
    if "cell_id" not in table.obs:
        raise ContractError("cannot link Xenium polygons without explicit source cell_id")
    table_ids = checked_ids(table.obs["cell_id"].tolist(), "Xenium table cell IDs")
    shape_ids = checked_ids(sdata.shapes["cell_boundaries"].index.tolist(), "Xenium polygon cell IDs")
    if table_ids != tuple(table.obs_names) or set(table_ids) != set(shape_ids):
        raise ContractError("Xenium table/polygon cell IDs do not agree completely; no inferred association")
    region_key = attrs[TableModel.REGION_KEY_KEY]
    table.obs[region_key] = "cell_boundaries"
    sdata.set_table_annotates_spatialelement(table_key, region="cell_boundaries", instance_key="cell_id")
    record = {"changed": True, "original_target": "cell_labels", "target": "cell_boundaries",
              "instance_key": "cell_id", "full_cell_id_agreement": True,
              "source_geometry_unchanged": True, "cells": len(table_ids)}
    table.uns["spatialmapkit_annotation_adapter"] = record
    return record


def execute_import(config):
    inspection = inspect_import(config)
    output = Path(config["output"])
    output.mkdir()
    write_json(output / "run_config.json", dict(config, code_version=code_identity()))
    write_json(output / "preflight.json", inspection)
    started = time.monotonic()
    try:
        sdata = None
        annotation_adapter = None
        source_adapter = None
        if config["platform"] == "cosmx" and config.get("reader_options", {}).get("cell_table_only", False):
            from .cosmx_csv import read_cosmx_cell_table
            table, source_adapter = read_cosmx_cell_table(config)
        elif config["platform"] == "generic_spatial_tsv":
            from .spatial_tsv import import_spatial_tsv
            table, source_adapter = import_spatial_tsv(config)
        elif config["platform"] == "generic_h5ad":
            table = ad.read_h5ad(config["source"])
            if "coordinate_file" in config:
                import pandas as pd
                coordinate_table = pd.read_csv(config["coordinate_file"])
                id_column = config["coordinate_id_column"]
                columns = config["coordinate_columns"]
                if id_column not in coordinate_table or set(columns) - set(coordinate_table.columns):
                    raise ContractError("coordinate sidecar lacks a declared ID or coordinate column")
                source_ids = checked_ids(table.obs_names.tolist(), "H5AD observations")
                coordinate_ids = checked_ids(coordinate_table[id_column].tolist(), "coordinate sidecar IDs")
                if set(source_ids) != set(coordinate_ids):
                    raise ContractError("coordinate sidecar ID set must exactly match H5AD observations")
                try:
                    coordinates = coordinate_table.set_index(id_column).loc[source_ids, columns].to_numpy(dtype=float)
                except (TypeError, ValueError) as exc:
                    raise ContractError("coordinate sidecar values must be numeric") from exc
                if coordinates.shape != (table.n_obs, len(columns)) or not np.isfinite(coordinates).all():
                    raise ContractError("coordinate sidecar must provide finite aligned x,y[,z] values")
                coordinate_key = config.get("coordinate_key", "spatial")
                table.obsm[coordinate_key] = coordinates
                source_adapter = {"coordinate_file": config["coordinate_file"],
                    "coordinate_id_column": id_column, "coordinate_columns": columns,
                    "exact_id_set_match": True, "reordered_to_h5ad_observation_order": coordinate_ids != source_ids}
        else:
            if config["platform"] == "spatialdata":
                from spatialdata import read_zarr
                sdata = read_zarr(config["source"])
            else:
                import spatialdata_io as io
                options = dict(config["reader_options"])
                if config["platform"] in {"visium", "visium_hd", "cosmx", "stereoseq"}:
                    options["dataset_id"] = config["dataset_id"]
                sdata = getattr(io, config["platform"])(config["source"], **options)
            name = config.get("table_key")
            if name is None:
                if len(sdata.tables) != 1:
                    raise ContractError(f"multiple/no native tables; choose table_key from {list(sdata.tables)}")
                name = next(iter(sdata.tables))
            if name not in sdata.tables:
                raise ContractError("requested table_key missing")
            if config["platform"] == "xenium":
                annotation_adapter = link_xenium_boundaries(sdata, name)
            table = sdata.tables[name]
        canonical = canonical_table(table, config)
        canonical.write_h5ad(output / "spatial.h5ad")
        source_audit = None
        if config["platform"] == "generic_spatial_tsv":
            from .spatial_tsv import audit_spatial_tsv_roundtrip
            imported = ad.read_h5ad(output / "spatial.h5ad", backed="r")
            try:
                source_audit = audit_spatial_tsv_roundtrip(config, imported)
            finally:
                imported.file.close()
            write_json(output / "source_audit.json", source_audit)
        elements = {}
        if sdata is not None:
            elements = {name: list(getattr(sdata, name)) for name in ("images", "labels", "shapes", "points", "tables")}
            if config.get("save_spatialdata", True):
                sdata.write(output / "spatialdata.zarr")
        report = {"status": "completed", "operation": "platform_import", "platform": config["platform"],
            "export_version": config["export_version"], "spatial_unit": config["spatial_unit"],
            "observations": canonical.n_obs, "features": canonical.n_vars, "spatialdata_elements": elements,
            "spatialdata_saved": sdata is not None and config.get("save_spatialdata", True),
            "annotation_adapter": annotation_adapter, "source_adapter": source_adapter,
            "source_audit": source_audit,
            "elapsed_seconds": time.monotonic() - started, "coordinate_calibration_verified": False,
            "claim": "validated matrix/ID/coordinate structure; platform/export metadata remains declared provenance"}
        write_json(output / "result.json", report)
        return report
    except Exception as exc:
        write_json(output / "failure.json", {"status": "failed", "error_type": type(exc).__name__, "message": str(exc)})
        raise
