"""Explicit spatial region extraction from Space Ranger 2 µm filtered outputs."""
import json
from pathlib import Path

import anndata as ad
import h5py
import numpy as np
import pandas as pd
from scipy import sparse

from .errors import ContractError
from .resources import Budget, preflight
from .workflow import code_identity, write_json


def load_region_config(config_path):
    path = Path(config_path).resolve()
    config = json.loads(path.read_text(encoding="utf-8"))
    required = {"schema_version", "source", "output", "dataset_id", "bbox_xyxy"}
    if not isinstance(config, dict) or not required <= set(config) or set(config) - (required | {"budget"}):
        raise ContractError("region config has missing or unknown fields")
    if config["schema_version"] != 1 or not isinstance(config["dataset_id"], str) or not config["dataset_id"].strip():
        raise ContractError("region config requires schema 1 and dataset_id")
    bbox = config["bbox_xyxy"]
    if (not isinstance(bbox, list) or len(bbox) != 4 or any(type(v) is not int for v in bbox)
            or bbox[0] < 0 or bbox[1] < 0 or bbox[2] <= bbox[0] or bbox[3] <= bbox[1]):
        raise ContractError("bbox_xyxy must be a nonnegative integer half-open rectangle")
    for key in ("source", "output"):
        if not isinstance(config[key], str) or not config[key].strip():
            raise ContractError(f"{key} must be a nonempty path")
        config[key] = str((path.parent / config[key]).resolve())
    Budget(**config.get("budget", {}))
    return config


def inspect_region(config):
    source, output = Path(config["source"]), Path(config["output"])
    inputs = [source / name for name in ("filtered_feature_bc_matrix.h5", "tissue_positions.parquet", "scalefactors_json.json")]
    if any(not p.is_file() for p in inputs) or output.exists() or not output.parent.is_dir():
        raise ContractError("Space Ranger files must exist and output must be new with existing parent")
    with h5py.File(inputs[0], "r") as f:
        matrix = f["matrix"]
        shape = tuple(int(v) for v in matrix["shape"][:])
        storage = sum(matrix[k].size * matrix[k].dtype.itemsize for k in ("data", "indices", "indptr", "barcodes"))
    estimate = storage * 2 + 2 * 1024**3
    return dict(preflight(estimate, Budget(**config.get("budget", {})), output.parent),
                source_shape_features_bins=shape, bbox_xyxy=config["bbox_xyxy"],
                bbox_coordinate_system="full_resolution_image_pixels", scope="explicit_region_only")


def execute_region(config):
    import pyarrow.dataset as ds

    inspection = inspect_region(config)
    source = Path(config["source"])
    x0, y0, x1, y1 = config["bbox_xyxy"]
    dataset = ds.dataset(source / "tissue_positions.parquet", format="parquet")
    condition = ((ds.field("pxl_col_in_fullres") >= x0) & (ds.field("pxl_col_in_fullres") < x1) &
                 (ds.field("pxl_row_in_fullres") >= y0) & (ds.field("pxl_row_in_fullres") < y1))
    positions = dataset.to_table(filter=condition, use_threads=False).to_pandas()
    if positions.empty or positions["barcode"].duplicated().any():
        raise ContractError("region has no positions or has duplicate position barcodes")
    positions = positions.set_index("barcode", verify_integrity=True)
    with h5py.File(source / "filtered_feature_bc_matrix.h5", "r") as f:
        matrix = f["matrix"]
        barcodes = matrix["barcodes"][:].astype(str)
        if len(np.unique(barcodes)) != len(barcodes):
            raise ContractError("filtered count matrix contains duplicate barcodes")
        # Pandas string indexes are object arrays. NumPy's object-array path
        # compares every candidate against the entire barcode axis; use a
        # fixed-width Unicode array so it can perform a sorted membership join.
        position_ids = np.asarray(positions.index.to_numpy(), dtype=str)
        selected = np.flatnonzero(np.isin(barcodes, position_ids))
        if not len(selected):
            raise ContractError("no selected positions have a filtered count barcode")
        shape = tuple(int(v) for v in matrix["shape"][:])
        counts = sparse.csc_matrix((matrix["data"][:], matrix["indices"][:], matrix["indptr"][:]), shape=shape)
        if np.any(counts.data < 0) or not np.issubdtype(counts.dtype, np.integer):
            raise ContractError("source counts must be nonnegative integers")
        counts = counts[:, selected].T.tocsr()
        features = matrix["features"]
        feature_ids = features["id"][:].astype(str)
        feature_names = features["name"][:].astype(str)
        feature_types = features["feature_type"][:].astype(str)
    if len(np.unique(feature_ids)) != len(feature_ids):
        raise ContractError("feature IDs must be unique")
    obs = positions.loc[barcodes[selected]].copy()
    coords = obs[["pxl_col_in_fullres", "pxl_row_in_fullres"]].to_numpy(dtype=float)
    if not np.isfinite(coords).all() or obs[["array_row", "array_col"]].duplicated().any():
        raise ContractError("selected positions require finite coordinates and unique array positions")
    with (source / "scalefactors_json.json").open(encoding="utf-8") as f:
        scalefactors = json.load(f)
    if scalefactors.get("bin_size_um") != 2 or not isinstance(scalefactors.get("microns_per_pixel"), (int, float)) or scalefactors["microns_per_pixel"] <= 0:
        raise ContractError("source must declare 2 µm bins and positive image calibration")
    var = pd.DataFrame({"reader_feature_name": feature_names, "feature_type": feature_types}, index=feature_ids)
    data = ad.AnnData(counts, obs=obs, var=var)
    data.obsm["spatial"] = coords
    data.obsm["region_pixels"] = coords - np.array([x0, y0])
    data.uns["spatialmapkit_input"] = {"platform": "visium_hd", "dataset_id": config["dataset_id"],
        "spatial_unit": "bin", "coordinate_unit": "pixel", "coordinate_system": "original_full_resolution_image",
        "region_xyxy_half_open": config["bbox_xyxy"], "scope": "explicit_region_only"}
    output = Path(config["output"])
    output.mkdir()
    data.write_h5ad(output / "spatial.h5ad")
    result = {"operation": "visium_hd_region_prepare", "code_version": code_identity(),
              "position_records_in_region": len(positions), "filtered_count_barcodes_in_region": len(selected),
              "region_positions_without_filtered_counts": len(positions) - len(selected),
              "features": len(feature_ids), "bbox_xyxy": config["bbox_xyxy"],
              "source_pixel_size_um": scalefactors["microns_per_pixel"], "image_to_bin_registration_verified": False}
    write_json(output / "run_config.json", dict(config, code_version=result["code_version"]))
    write_json(output / "preflight.json", inspection)
    write_json(output / "result.json", result)
    return result
