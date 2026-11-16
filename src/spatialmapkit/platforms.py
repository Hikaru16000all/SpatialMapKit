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
              "unmatched_policy", "duplicate_policy", "exclude_feature_columns",
              "raw_call_layout", "call_table_file", "cell_stats_file", "cell_labels_file", "fov_id"},
    "merscope": {"z_layers", "region_name", "slide_name", "transcripts", "cells_boundaries", "cells_table", "mosaic_images",
                 "cell_table_only", "counts_file", "metadata_file", "cell_id_column", "coordinate_x_column", "coordinate_y_column"},
    "stereoseq": {"read_square_bin", "optional_tif"},
    "generic_h5ad": set(), "spatialdata": set(),
}


def load_import_config(path):
    path = Path(path).resolve()
    config = json.loads(path.read_text(encoding="utf-8"))
    required = {"schema_version", "platform", "source", "output", "dataset_id", "export_version",
                "spatial_unit", "coordinate_unit", "coordinate_system", "estimated_memory_gib"}
    allowed = required | {"reader_options", "coordinate_key", "coordinate_file", "coordinate_id_column",
        "coordinate_columns", "table_key", "feature_id_column", "save_spatialdata", "budget",
        "segmentation_metadata", "observation_id_strategy"}
    if not isinstance(config, dict) or not required <= set(config) or set(config) - allowed:
        raise ContractError("platform import config has missing or unknown fields")
    if config["schema_version"] != 1 or config["platform"] not in READER_OPTIONS:
        raise ContractError("unsupported platform/schema")
    for key in ("dataset_id", "export_version", "coordinate_system"):
        if not isinstance(config[key], str) or not config[key].strip():
            raise ContractError(f"explicit {key} required")
    segmentation_metadata = config.get("segmentation_metadata")
    if segmentation_metadata is not None:
        metadata_fields = {"method", "software", "software_version", "geometry_asset", "quality_evidence"}
        if (not isinstance(segmentation_metadata, dict) or not segmentation_metadata
                or set(segmentation_metadata) - metadata_fields
                or any(not isinstance(value, str) or not value.strip()
                       for value in segmentation_metadata.values())):
            raise ContractError("segmentation_metadata must contain recognized fields with nonempty string values")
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
    if config["platform"] == "stereoseq" and "read_square_bin" in options:
        if not isinstance(options["read_square_bin"], bool):
            raise ContractError("Stereo-seq read_square_bin must be boolean")
    table_only = options.get("cell_table_only", False)
    if not isinstance(table_only, bool) or (table_only and config["platform"] not in {"cosmx", "merscope"}):
        raise ContractError("cell_table_only is a boolean option available only for CosMx and MERSCOPE")
    if table_only:
        if config["platform"] == "cosmx" and "transcripts" in options:
            raise ContractError("CosMx cell-table-only imports do not ingest transcript-point tables")
        if config["platform"] == "merscope":
            if (not {"counts_file", "metadata_file"} <= set(options)
                    or options.get("cells_table", True) is not True
                    or any(options.get(name, False) for name in ("transcripts", "cells_boundaries", "mosaic_images"))):
                raise ContractError("MERSCOPE table-only imports require counts_file and metadata_file with only cells_table enabled")
            for name, default in (("cell_id_column", "EntityID"), ("coordinate_x_column", "center_x"),
                                  ("coordinate_y_column", "center_y")):
                if not isinstance(options.get(name, default), str) or not options.get(name, default).strip():
                    raise ContractError(f"MERSCOPE {name} must be a nonempty column name")
        if config.get("save_spatialdata", False):
            raise ContractError("cell-table-only imports cannot claim/save a complete SpatialData package")
        config["save_spatialdata"] = False
    raw_call_layout = options.get("raw_call_layout")
    if raw_call_layout is not None:
        required_raw = {"call_table_file", "cell_stats_file", "cell_labels_file", "fov_id"}
        if (config["platform"] != "cosmx" or not table_only or raw_call_layout != "bruker_fov_v1"
                or not required_raw <= set(options)
                or {"expression_file", "metadata_file"} & set(options)):
            raise ContractError("Bruker raw FOV layout requires CosMx cell_table_only and call, Cell_Stats, label and FOV declarations")
        if not isinstance(options["fov_id"], (str, int)) or not str(options["fov_id"]).strip():
            raise ContractError("Bruker raw FOV import requires a nonempty fov_id")
        options["fov_id"] = str(options["fov_id"])
        config.setdefault("coordinate_key", "fov_local")
        if config["coordinate_key"] != "fov_local":
            raise ContractError("Bruker raw FOV coordinates must retain their FOV-local coordinate key")
    if config["platform"] == "visium_hd":
        expected_hd = "cell" if options.get("load_segmentations_only", False) else "bin"
        if config["spatial_unit"] != expected_hd:
            raise ContractError("HD spatial_unit must match segmented-cell versus binned reader mode")
        options.setdefault("load_segmentations_only", False)
    for key in ("source", "output"):
        if not isinstance(config[key], str) or not config[key]:
            raise ContractError("source/output paths required")
        config[key] = str((path.parent / config[key]).resolve())
    direct_cellbin_gef = (config["platform"] == "stereoseq" and Path(config["source"]).is_file()
                          and Path(config["source"]).name.endswith(".cellbin.gef"))
    id_strategy = config.get("observation_id_strategy")
    if id_strategy is None:
        id_strategy = "source_cell_id" if direct_cellbin_gef else None
    elif not direct_cellbin_gef:
        raise ContractError("observation_id_strategy is supported only for direct Stereo-seq CellBin GEF imports")
    elif id_strategy not in {"source_cell_id", "spatial_coordinate"}:
        raise ContractError("observation_id_strategy must be source_cell_id or spatial_coordinate")
    if direct_cellbin_gef:
        config["observation_id_strategy"] = id_strategy
    else:
        config.pop("observation_id_strategy", None)
    # Path-valued reader overrides resolve relative to the source directory.
    for key in {"fullres_image_file", "tissue_positions_file", "scalefactors_file",
                "expression_file", "metadata_file", "counts_file"} & set(options):
        if not isinstance(options[key], str) or not options[key]:
            raise ContractError(f"reader option {key} must be a nonempty relative path")
        options[key] = str((Path(config["source"]) / options[key]).resolve())
    sidecar_keys = {"coordinate_file", "coordinate_id_column", "coordinate_columns"}
    if sidecar_keys & set(config):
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
    stereoseq_assets = None
    if config["platform"] == "stereoseq":
        stereoseq_assets = inspect_stereoseq_layout(source, config)
    native_cellbin_gef = (config["platform"] == "stereoseq" and source.is_file()
                          and source.name.endswith(".cellbin.gef"))
    table_only = (config["platform"] in {"cosmx", "merscope"}
                  and config.get("reader_options", {}).get("cell_table_only", False))
    if config["platform"] == "cosmx" and config.get("reader_options", {}).get("raw_call_layout") == "bruker_fov_v1":
        from .cosmx_csv import _source_file
        options = dict(config["reader_options"], _root=str(source.resolve()))
        for key in ("call_table_file", "cell_stats_file", "cell_labels_file"):
            _source_file(options, key, "")
    if config["platform"] == "merscope" and table_only:
        from .merscope_csv import validate_merscope_files
        validate_merscope_files(config)
    if (config["platform"] not in {"generic_h5ad", "spatialdata"} and not table_only
            and not native_cellbin_gef
            and version("spatialdata-io") != READER_VERSION):
        raise ContractError(f"native platform readers require spatialdata-io=={READER_VERSION}")
    estimated_bytes = int(config["estimated_memory_gib"] * 1024**3)
    if native_cellbin_gef:
        estimated_bytes = max(estimated_bytes, stereoseq_assets["estimated_working_bytes"])
    report = preflight(estimated_bytes, Budget(**config.get("budget", {})), output.parent)
    result = dict(report, platform=config["platform"], export_version=config["export_version"],
                  coordinate_unit_declared=config["coordinate_unit"], coordinate_calibration_verified=False,
                  observation_id_strategy=config.get("observation_id_strategy", "native_observation_id"))
    if stereoseq_assets is not None and not native_cellbin_gef:
        stereoseq_assets["axis_validation"] = validate_stereoseq_axes(source, stereoseq_assets)
        result["stereoseq_assets"] = stereoseq_assets
    elif native_cellbin_gef:
        result["stereoseq_assets"] = stereoseq_assets
    return result


def inspect_stereoseq_layout(source, config):
    """Validate the legacy SpatialData layout or a directly supplied native CellBin GEF."""
    root = Path(source)
    if root.is_file():
        if not root.name.endswith(".cellbin.gef"):
            raise ContractError("direct Stereo-seq input must be a native *.cellbin.gef file")
        return inspect_stereoseq_cellbin_gef(root)
    cellcut = root / "041.cellcut"
    cellcluster = root / "051.cellcluster"
    tissuecut = root / "04.tissuecut"
    register = root / "03.register"
    if not cellcut.is_dir() or not cellcluster.is_dir():
        raise ContractError("Stereo-seq cell import requires 041.cellcut and 051.cellcluster directories")
    if not register.is_dir() or not tissuecut.is_dir():
        raise ContractError("Stereo-seq reader requires 03.register and 04.tissuecut directories, even when image and square-bin data are absent")
    cellbin = sorted(path.name for path in cellcut.iterdir()
                     if path.is_file() and path.name.endswith(".cellbin.gef"))
    cell_tables = sorted(path.name for path in cellcluster.iterdir()
                         if path.is_file() and path.name.endswith("cell.cluster.h5ad"))
    if len(cellbin) != 1 or len(cell_tables) != 1:
        raise ContractError("Stereo-seq cell import requires exactly one *.cellbin.gef and one *cell.cluster.h5ad")
    read_square_bin = config["reader_options"].get("read_square_bin", True)
    square_bins = []
    if read_square_bin:
        square_bins = sorted(path.name for path in tissuecut.iterdir()
                             if path.is_file() and path.suffix == ".gef"
                             and not path.name.endswith((".raw.gef", ".cellbin.gef", ".tissuecut.gef")))
        if len(square_bins) != 1:
            raise ContractError("Stereo-seq read_square_bin requires exactly one square-bin *.gef file")
    return {"reader": "spatialdata-io==0.7.1.stereoseq", "cellbin_gef": cellbin[0],
            "cell_cluster_h5ad": cell_tables[0], "square_bin_gef": square_bins[0] if square_bins else None,
            "read_square_bin": read_square_bin, "source_layout_validated": True}


def _decode_gef_ids(values):
    return [value.decode("utf-8") if isinstance(value, (bytes, np.bytes_)) else str(value)
            for value in values]


def inspect_stereoseq_cellbin_gef(path):
    """Read native GEF axes and bounded metadata without loading expression values."""
    import h5py

    with h5py.File(path, "r") as gef:
        if "cellBin" not in gef:
            raise ContractError("Stereo-seq input lacks the required cellBin group")
        group = gef["cellBin"]
        required = {"cell", "gene", "cellExp", "geneExp", "cellBorder"}
        if required - set(group):
            raise ContractError("Stereo-seq CellBin GEF lacks required cell, gene, expression or boundary datasets")
        cells_ds, genes_ds, cell_exp_ds = group["cell"], group["gene"], group["cellExp"]
        cell_fields, gene_fields, exp_fields = cells_ds.dtype.names, genes_ds.dtype.names, cell_exp_ds.dtype.names
        if not cell_fields or not {"id", "x", "y", "offset", "geneCount"} <= set(cell_fields):
            raise ContractError("Stereo-seq GEF cell records lack required IDs, coordinates or expression offsets")
        if not gene_fields or not {"geneID", "geneName"} <= set(gene_fields):
            raise ContractError("Stereo-seq GEF gene records lack stable IDs and display names")
        gene_exp_fields = group["geneExp"].dtype.names
        if not exp_fields or not {"geneID", "count"} <= set(exp_fields):
            raise ContractError("Stereo-seq GEF cellExp records lack gene indices and counts")
        if not gene_exp_fields or not {"cellID", "count"} <= set(gene_exp_fields):
            raise ContractError("Stereo-seq GEF geneExp records lack cell indices and counts")
        if not {"offset", "cellCount", "expCount"} <= set(gene_fields):
            raise ContractError("Stereo-seq GEF gene records lack expression offsets and totals")
        format_version = int(np.asarray(gef.attrs.get("version", [-1])).reshape(-1)[0])
        if format_version != 4:
            raise ContractError(f"unsupported direct Stereo-seq CellBin GEF format version: {format_version}")
        cells, genes = cells_ds[:], genes_ds[:]
        cell_ids = _decode_gef_ids(cells["id"])
        gene_ids = _decode_gef_ids(genes["geneID"])
        checked_ids(cell_ids, "Stereo-seq GEF cell IDs")
        checked_ids(gene_ids, "Stereo-seq GEF stable gene IDs")
        if group["cellBorder"].shape != (len(cells), 32, 2):
            raise ContractError("Stereo-seq GEF cellBorder must contain 32 two-dimensional vertices per cell")
        offsets = cells["offset"].astype(np.uint64)
        counts = cells["geneCount"].astype(np.uint64)
        expected_offsets = np.concatenate((np.array([0], dtype=np.uint64), np.cumsum(counts)))
        if not np.array_equal(offsets, expected_offsets[:-1]) or int(expected_offsets[-1]) != cell_exp_ds.shape[0]:
            raise ContractError("Stereo-seq GEF cell expression offsets do not exactly cover cellExp")
        if not len(cells) or not len(genes) or not cell_exp_ds.shape[0]:
            raise ContractError("Stereo-seq CellBin GEF must contain cells, stable gene IDs and expression entries")
        resolution = int(np.asarray(gef.attrs.get("resolution", [0])).reshape(-1)[0])
        chip_id = gef.attrs.get("sn", "")
        if isinstance(chip_id, bytes):
            chip_id = chip_id.decode("utf-8")
        cell_count, gene_count, nnz = len(cells), len(genes), cell_exp_ds.shape[0]
        return {"reader": "spatialmapkit.stereoseq_cellbin_gef_v1", "source_layout_validated": True,
                "format_version": format_version, "geftool_version": np.asarray(gef.attrs.get("geftool_ver", [])).reshape(-1).tolist(),
                "chip_id": str(chip_id), "resolution_nm": resolution,
                "cell_count": cell_count, "gene_count": gene_count, "cell_expression_entries": nnz,
                "duplicate_display_gene_names": len(set(_decode_gef_ids(genes["geneName"]))) != gene_count,
                "cell_border_shape": list(group["cellBorder"].shape),
                "coordinate_bounds": [[int(cells["x"].min()), int(cells["y"].min())],
                                       [int(cells["x"].max()), int(cells["y"].max())]],
                "estimated_working_bytes": max(int(Path(path).stat().st_size) * 3,
                    int(nnz) * 12 + int(cell_count) * 256 + int(gene_count) * 128)}


def read_stereoseq_cellbin_gef(config):
    """Read exact integer cell-by-gene counts, source IDs, centroids and border deltas."""
    import h5py
    import pandas as pd

    with h5py.File(config["source"], "r") as gef:
        group = gef["cellBin"]
        cells, genes = group["cell"][:], group["gene"][:]
        cell_exp = group["cellExp"][:]
        cell_border = group["cellBorder"][:]
        cell_ids = cells["id"].astype(np.uint64)
        gene_ids = _decode_gef_ids(genes["geneID"])
        gene_names = _decode_gef_ids(genes["geneName"])
        offsets = cells["offset"].astype(np.uint64)
        gene_counts = cells["geneCount"].astype(np.uint64)
        expected_offsets = np.concatenate((np.array([0], dtype=np.uint64), np.cumsum(gene_counts)))
        if not np.array_equal(offsets, expected_offsets[:-1]) or int(expected_offsets[-1]) != len(cell_exp):
            raise ContractError("Stereo-seq GEF cellExp rows are not in exact source-cell order")
        if len(set(gene_ids)) != len(gene_ids) or int(cell_exp["geneID"].max(initial=0)) >= len(gene_ids):
            raise ContractError("Stereo-seq GEF has duplicate stable gene IDs or an out-of-range gene index")
        if np.any(cell_exp["count"] == 0):
            raise ContractError("Stereo-seq GEF cellExp contains explicit zero counts")
        indptr = expected_offsets.astype(np.int64)
        matrix = sparse.csr_matrix((cell_exp["count"], cell_exp["geneID"], indptr),
                                   shape=(len(cells), len(genes)))
        source_entries_sorted = matrix.has_sorted_indices
        if not source_entries_sorted:
            matrix.sort_indices()
        if not matrix.has_canonical_format:
            raise ContractError("Stereo-seq GEF cellExp contains duplicate cell-gene entries")
        gene_exp = group["geneExp"][:]
        gene_offsets = genes["offset"].astype(np.uint64)
        gene_counts = genes["cellCount"].astype(np.uint64)
        expected_gene_offsets = np.concatenate((np.array([0], dtype=np.uint64), np.cumsum(gene_counts)))
        nonempty_genes = gene_counts > 0
        if (not np.array_equal(gene_offsets[nonempty_genes], expected_gene_offsets[:-1][nonempty_genes])
                or int(expected_gene_offsets[-1]) != len(gene_exp)):
            raise ContractError("Stereo-seq GEF nonempty gene offsets do not exactly cover geneExp")
        gene_matrix = sparse.csr_matrix((gene_exp["count"], gene_exp["cellID"],
            expected_gene_offsets.astype(np.int64)), shape=(len(genes), len(cells)))
        if np.any(gene_exp["count"] == 0):
            raise ContractError("Stereo-seq GEF geneExp contains explicit zero counts")
        gene_entries_sorted = gene_matrix.has_sorted_indices
        if not gene_entries_sorted:
            gene_matrix.sort_indices()
        if not gene_matrix.has_canonical_format:
            raise ContractError("Stereo-seq GEF geneExp contains duplicate gene-cell entries")
        if (matrix != gene_matrix.transpose().tocsr()).nnz:
            raise ContractError("Stereo-seq GEF cellExp and geneExp do not encode identical counts")
        coordinates = np.column_stack((cells["x"], cells["y"])).astype(np.float64)
        if not np.isfinite(coordinates).all():
            raise ContractError("Stereo-seq GEF contains non-finite cell coordinates")
        id_strategy = config.get("observation_id_strategy", "source_cell_id")
        if id_strategy == "spatial_coordinate":
            ids = [f"{config['dataset_id']}:xy:{int(x)}:{int(y)}"
                   for x, y in zip(cells["x"], cells["y"])]
        else:
            ids = [f"{config['dataset_id']}:{int(value)}" for value in cell_ids]
        checked_ids(ids, "Stereo-seq observation IDs")
        obs = pd.DataFrame({"source_gef_cell_id": cell_ids,
            "source_cluster_id": cells["clusterID"] if "clusterID" in cells.dtype.names else np.zeros(len(cells), dtype=np.uint32),
            "source_cell_area": cells["area"] if "area" in cells.dtype.names else np.zeros(len(cells), dtype=np.uint32),
            "source_dnb_count": cells["dnbCount"] if "dnbCount" in cells.dtype.names else np.zeros(len(cells), dtype=np.uint32)},
            index=ids)
        var = pd.DataFrame({"gene_ids": gene_ids, "gene_name": gene_names}, index=gene_ids)
        table = ad.AnnData(X=matrix, obs=obs, var=var,
            obsm={"spatial": coordinates, "cell_border_delta": cell_border,
                  "cell_border_valid": ~np.all(cell_border == 32767, axis=2)})
        total_counts = int(cell_exp["count"].sum(dtype=np.uint64))
        if "expCount" in cells.dtype.names and int(cells["expCount"].sum(dtype=np.uint64)) != total_counts:
            raise ContractError("Stereo-seq GEF cell totals do not match cellExp values")
        if "expCount" in genes.dtype.names and int(genes["expCount"].sum(dtype=np.uint64)) != total_counts:
            raise ContractError("Stereo-seq GEF gene totals do not match cellExp values")
        report = {"reader": "spatialmapkit.stereoseq_cellbin_gef_v1", "cell_axis": "cellBin/cell.id",
            "feature_axis": "cellBin/gene.geneID", "matrix_source": "cellBin/cellExp",
            "counts_are_integer_and_nonnegative": True, "source_cell_order_preserved": True,
            "source_feature_order_preserved": True, "cell_count": len(cells), "gene_count": len(genes),
            "nonzero_entries": len(cell_exp), "total_counts": total_counts,
            "source_entries_sorted": source_entries_sorted, "gene_entries_sorted": gene_entries_sorted,
            "cell_gene_reverse_index_exact": True,
            "duplicate_gene_names_retained_as_metadata": len(set(gene_names)) != len(gene_names),
            "cell_border_source": "cellBin/cellBorder delta vertices; 32767,32767 denotes padding",
            "coordinate_resolution_nm": int(np.asarray(gef.attrs["resolution"]).reshape(-1)[0]),
            "coordinate_transform": "raw GEF center coordinates; no transform applied",
            "observation_id_strategy": id_strategy}
        table.uns["spatialmapkit_stereoseq_gef"] = report
    return table, report


def validate_stereoseq_axes(source, assets):
    """Reject positional attachment unless cell and gene axes match the GEF."""
    import h5py

    root = Path(source)
    table = ad.read_h5ad(root / "051.cellcluster" / assets["cell_cluster_h5ad"], backed="r")
    try:
        with h5py.File(root / "041.cellcut" / assets["cellbin_gef"], "r") as gef:
            cells, genes = gef["cellBin/cell"], gef["cellBin/gene"]
            if not cells.dtype.names or not genes.dtype.names:
                raise ContractError("Stereo-seq GEF cell and gene axes must be named records")
            cell_values = cells.fields(cells.dtype.names[0])[:]
            gene_values = genes.fields(genes.dtype.names[0])[:]

        def strings(values):
            return [value.decode("utf-8") if isinstance(value, (bytes, np.bytes_)) else str(value)
                    for value in values]

        gef_cells, gef_genes = strings(cell_values), strings(gene_values)
        if len(set(gef_cells)) != len(gef_cells) or len(set(gef_genes)) != len(gef_genes):
            raise ContractError("Stereo-seq GEF cell and gene IDs must be unique")
        cell_candidates = {"obs_names": strings(table.obs_names)}
        for column in ("cellID", "id"):
            if column in table.obs:
                cell_candidates[f"obs.{column}"] = strings(table.obs[column])
        gene_candidates = {"var_names": strings(table.var_names)}
        if "geneName" in table.var:
            gene_candidates["var.geneName"] = strings(table.var["geneName"])
        cell_match = next((name for name, ids in cell_candidates.items() if ids == gef_cells), None)
        gene_match = next((name for name, ids in gene_candidates.items() if ids == gef_genes), None)
        if cell_match is None or gene_match is None:
            raise ContractError("Stereo-seq H5AD and GEF cell/gene IDs must match exactly in source order")
        return {"cell_axis": cell_match, "gene_axis": gene_match,
                "cells": len(gef_cells), "genes": len(gef_genes), "exact_order_match": True}
    finally:
        table.file.close()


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
    table_only = (config["platform"] in {"cosmx", "merscope"}
                  and config.get("reader_options", {}).get("cell_table_only", False))
    result.uns["spatialmapkit_input"] = {
        "dataset_id": config["dataset_id"], "platform": config["platform"], "export_version": config["export_version"],
        "spatial_unit": config["spatial_unit"], "coordinate_unit": config["coordinate_unit"],
        "coordinate_system": config["coordinate_system"], "source_coordinate_key": key,
        "coordinate_calibration_status": "declared_not_independently_verified",
        "observation_id_strategy": config.get("observation_id_strategy", "source_cell_id"),
        "feature_id_source": feature_column or "reader_index", "source": config["source"],
        "segmentation_provenance": "source_provided" if config["spatial_unit"] == "cell" else "not_cell_segmented",
        "segmentation_metadata": config.get("segmentation_metadata"),
        "segmentation_metadata_status": ("provided_not_independently_validated"
            if config.get("segmentation_metadata") is not None else "not_provided"),
        "reader_version": ("spatialmapkit_cosmx_bruker_raw_fov_v1"
            if config["platform"] == "cosmx" and config.get("reader_options", {}).get("raw_call_layout") == "bruker_fov_v1" else
            "spatialmapkit_cosmx_cell_csv_v1" if config["platform"] == "cosmx" and table_only else
            "spatialmapkit_merscope_cell_csv_v1" if config["platform"] == "merscope" and table_only else
            "spatialmapkit.stereoseq_cellbin_gef_v1" if config["platform"] == "stereoseq"
                and Path(config["source"]).is_file() else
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
        if config["platform"] == "merscope" and config.get("reader_options", {}).get("cell_table_only", False):
            from .merscope_csv import read_merscope_cell_table
            table, source_adapter = read_merscope_cell_table(config)
        elif config["platform"] == "cosmx" and config.get("reader_options", {}).get("cell_table_only", False):
            if config["reader_options"].get("raw_call_layout") == "bruker_fov_v1":
                from .cosmx_csv import read_bruker_raw_fov
                table, source_adapter = read_bruker_raw_fov(config)
            else:
                from .cosmx_csv import read_cosmx_cell_table
                table, source_adapter = read_cosmx_cell_table(config)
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
            if config["platform"] == "stereoseq" and Path(config["source"]).is_file():
                table, source_adapter = read_stereoseq_cellbin_gef(config)
                source_adapter = dict(inspection["stereoseq_assets"], **source_adapter)
            elif config["platform"] == "spatialdata":
                from spatialdata import read_zarr
                sdata = read_zarr(config["source"])
            else:
                import spatialdata_io as io
                options = dict(config["reader_options"])
                if config["platform"] in {"visium", "visium_hd", "cosmx", "stereoseq"}:
                    options["dataset_id"] = config["dataset_id"]
                if config["platform"] == "stereoseq":
                    assets = inspect_stereoseq_layout(config["source"], config)
                    source_adapter = {"stereoseq_axis_validation": validate_stereoseq_axes(config["source"], assets)}
                sdata = getattr(io, config["platform"])(config["source"], **options)
            if sdata is not None:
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
        if config["platform"] == "stereoseq" and Path(config["source"]).is_file():
            from .stereoseq_gef_audit import audit_cellbin_import
            source_audit = audit_cellbin_import(config["source"], output / "spatial.h5ad",
                dataset_id=config["dataset_id"], output=output / "source_audit.json",
                observation_id_strategy=config.get("observation_id_strategy", "source_cell_id"))
        if config["platform"] == "cosmx" and config.get("reader_options", {}).get("raw_call_layout") == "bruker_fov_v1":
            from .cosmx_csv import audit_bruker_raw_fov
            source_audit = audit_bruker_raw_fov(config, output / "spatial.h5ad",
                memory_mib=int(config.get("budget", {}).get("memory_gib", 8) * 1024))
            write_json(output / "source_audit.json", source_audit)
        if config["platform"] == "merscope" and config.get("reader_options", {}).get("cell_table_only", False):
            from .merscope_csv import audit_merscope_csv
            source_audit = audit_merscope_csv(config, output / "spatial.h5ad",
                memory_mib=int(config.get("budget", {}).get("memory_gib", 8) * 1024))
            write_json(output / "source_audit.json", source_audit)
        if (config["platform"] == "merscope"
                and not config.get("reader_options", {}).get("cell_table_only", False)
                and (Path(config["source"]) / "cell_by_gene.csv").is_file()
                and (Path(config["source"]) / "cell_metadata.csv").is_file()):
            from .merscope_audit import audit_merscope_cell_tables
            source_audit = audit_merscope_cell_tables(config["source"], output / "spatial.h5ad",
                block_rows=512,
                memory_mib=int(config.get("budget", {}).get("memory_gib", 8) * 1024))
            write_json(output / "source_audit.json", source_audit)
        elements = {}
        if sdata is not None:
            elements = {name: list(getattr(sdata, name)) for name in ("images", "labels", "shapes", "points", "tables")}
            if config.get("save_spatialdata", True):
                sdata.write(output / "spatialdata.zarr")
        report = {"status": "completed", "operation": "platform_import", "platform": config["platform"],
            "export_version": config["export_version"], "spatial_unit": config["spatial_unit"],
            "observations": canonical.n_obs, "features": canonical.n_vars, "spatialdata_elements": elements,
            "segmentation_metadata": config.get("segmentation_metadata"),
            "segmentation_metadata_status": ("provided_not_independently_validated"
                if config.get("segmentation_metadata") is not None else "not_provided"),
            "observation_id_strategy": config.get("observation_id_strategy", "native_observation_id"),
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
