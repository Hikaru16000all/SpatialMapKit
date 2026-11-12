"""Native Bin2cell aggregation with complete original-bin membership audit."""
from importlib.metadata import version
import json
import os
from pathlib import Path
import time

import numpy as np
import pandas as pd
from scipy import sparse

from .data import matrix_storage, read_matrix
from .errors import ContractError
from .resources import Budget, preflight
from .workflow import code_identity, write_json


def load_reconstruction_config(path):
    path = Path(path).resolve()
    config = json.loads(path.read_text(encoding="utf-8"))
    required = {"schema_version", "source", "output", "dataset_id", "source_platform", "bin_size_um", "pixel_size_um", "labels_source"}
    allowed = required | {"labels_column", "labels_npz", "labels_image_mpp", "labels_spatial_key", "secondary_labels_npz", "secondary_labels_mpp", "destripe", "expand_distance_bins", "expansion_k", "budget"}
    if not isinstance(config, dict) or not required <= set(config) or set(config) - allowed:
        raise ContractError("reconstruction config has missing or unknown fields")
    if config["schema_version"] != 1 or config["source_platform"] != "visium_hd" or config["bin_size_um"] != 2:
        raise ContractError("this native Bin2cell route only accepts declared 2 µm Visium HD bins")
    if not all(isinstance(config[key], str) and config[key].strip() for key in ("dataset_id", "labels_source")):
        raise ContractError("dataset identity and label provenance required")
    if ("labels_column" in config) == ("labels_npz" in config):
        raise ContractError("choose exactly one existing labels_column or sparse labels_npz")
    for key in ("source", "output", "labels_npz", "secondary_labels_npz"):
        if key in config:
            if not isinstance(config[key], str) or not config[key]:
                raise ContractError(f"nonempty {key} path required")
            config[key] = str((path.parent / config[key]).resolve())
    for key in ("pixel_size_um", "labels_image_mpp", "secondary_labels_mpp"):
        if key in config and (not isinstance(config[key], (int, float)) or isinstance(config[key], bool)
                              or not np.isfinite(config[key]) or config[key] <= 0):
            raise ContractError(f"{key} must be finite and positive")
    if "labels_column" in config and (not isinstance(config["labels_column"], str) or not config["labels_column"]):
        raise ContractError("labels_column must be a nonempty source column name")
    if "labels_spatial_key" in config and ("labels_npz" not in config
            or not isinstance(config["labels_spatial_key"], str) or not config["labels_spatial_key"]):
        raise ContractError("labels_spatial_key requires a sparse mask and a nonempty obsm key")
    if "secondary_labels_npz" in config and "secondary_labels_mpp" not in config:
        raise ContractError("secondary GEX labels require an explicit array-grid mpp")
    if not isinstance(config.get("destripe", False), bool):
        raise ContractError("destripe must be explicitly boolean")
    distance = config.get("expand_distance_bins", 0)
    if not isinstance(distance, int) or isinstance(distance, bool) or distance < 0:
        raise ContractError("expand_distance_bins must be a nonnegative integer")
    k = config.get("expansion_k", 4)
    if not isinstance(k, int) or isinstance(k, bool) or k < 2:
        raise ContractError("expansion_k must be an integer >=2")
    Budget(**config.get("budget", {}))
    return config


def inspect_reconstruction(config):
    if version("bin2cell") != "0.3.5":
        raise ContractError("reconstruction requires pinned bin2cell==0.3.5")
    storage = matrix_storage(config["source"])
    rows, columns = storage["shape"]
    output = Path(config["output"])
    if output.exists() or not output.parent.is_dir():
        raise ContractError("reconstruction output must be new with an existing parent")
    if "labels_npz" in config and not Path(config["labels_npz"]).is_file():
        raise ContractError("sparse segmentation mask missing")
    if "secondary_labels_npz" in config and not Path(config["secondary_labels_npz"]).is_file():
        raise ContractError("secondary GEX segmentation mask missing")
    label_bytes = sum(Path(config[key]).stat().st_size * 4
                      for key in ("labels_npz", "secondary_labels_npz") if key in config)
    # Bin2cell keeps counts and its cell-to-bin aggregation sparse. Bound that
    # work from the actual stored entries, while reserving 2 KiB per bin for
    # AnnData/pandas metadata copies and other row-wise intermediates.
    estimated = storage["working_bytes"] + rows * 2048 + columns * 64 + label_bytes + 512 * 1024**2
    return dict(preflight(estimated, Budget(**config.get("budget", {})), output.parent),
                bins=rows, features=columns, native_version="0.3.5")


def reconstruct_bins(bins, config):
    if version("bin2cell") != "0.3.5":
        raise ContractError("native Bin2cell version differs from pinned adapter")
    import bin2cell as b2c
    data = bins.copy()
    metadata = data.uns.get("spatialmapkit_input", {})
    if metadata and (metadata.get("spatial_unit") != "bin" or metadata.get("coordinate_unit") != "pixel"):
        raise ContractError("Bin2cell input metadata must declare bins in original image pixels")
    if metadata.get("platform") not in {None, "visium_hd", "generic_h5ad", "spatialdata"}:
        raise ContractError("source platform metadata contradicts the Visium HD reconstruction route")
    if "spatial" not in data.obsm:
        raise ContractError("full-resolution image pixel coordinates required")
    coords = np.asarray(data.obsm["spatial"], dtype=float)
    if coords.shape != (data.n_obs, 2) or not np.isfinite(coords).all():
        raise ContractError("aligned finite x/y coordinates required")
    if not {"array_row", "array_col"} <= set(data.obs):
        raise ContractError("native 2 µm array_row/array_col coordinates required")
    array = data.obs[["array_row", "array_col"]].to_numpy()
    if not np.isfinite(array).all() or not np.equal(array, np.floor(array)).all() or len(np.unique(array, axis=0)) != data.n_obs:
        raise ContractError("native bin array coordinates must be finite, integer and unique")
    values = data.X.data if sparse.issparse(data.X) else np.asarray(data.X)
    if not np.isfinite(values).all() or (values < 0).any() or not np.equal(values, np.floor(values)).all():
        raise ContractError("this reconstruction input must contain original nonnegative integer counts")
    data.X = sparse.csr_matrix(data.X)
    raw = data.X.copy()
    library = config["dataset_id"]
    if "spatial" not in data.uns:
        data.uns["spatial"] = {library: {"scalefactors": {
            "spot_diameter_fullres": 2 / config["pixel_size_um"], "microns_per_pixel": config["pixel_size_um"]}}}
    else:
        libraries = list(data.uns["spatial"])
        if len(libraries) != 1:
            raise ContractError("ambiguous multi-library Bin2cell input")
        factors = data.uns["spatial"][libraries[0]]["scalefactors"]
        if "microns_per_pixel" in factors and not np.isclose(factors["microns_per_pixel"], config["pixel_size_um"]):
            raise ContractError("source pixel calibration disagrees with requested reconstruction")
        if "spot_diameter_fullres" not in factors:
            raise ContractError("native spatial scalefactors lack bin diameter")
        factors.setdefault("microns_per_pixel", config["pixel_size_um"])
    outside = 0
    secondary_outside = 0
    if "labels_npz" in config:
        spatial_key = config.get("labels_spatial_key", "spatial")
        if spatial_key not in data.obsm:
            raise ContractError("declared segmentation coordinate key is missing from source H5AD")
        mask = sparse.load_npz(config["labels_npz"])
        if mask.ndim != 2 or not np.isfinite(mask.data).all() or (mask.data < 0).any() or not np.equal(mask.data, np.floor(mask.data)).all():
            raise ContractError("segmentation must be a nonnegative integer sparse label image")
        pixels = b2c.get_mpp_coords(data, basis="spatial", spatial_key=spatial_key,
                                    mpp=config.get("labels_image_mpp"))
        inside = (pixels[:, 0] >= 0) & (pixels[:, 0] < mask.shape[0]) & (pixels[:, 1] >= 0) & (pixels[:, 1] < mask.shape[1])
        outside = int((~inside).sum())
        if not inside.any():
            raise ContractError("all bins fall outside the segmentation; verify image registration/calibration")
        mask_path = Path(config["labels_npz"]).resolve()
        b2c.insert_labels(data, mask_path.as_posix(), basis="spatial", spatial_key=spatial_key,
            mpp=config.get("labels_image_mpp"), labels_key="smk_labels")
        # Upstream stores an absolute Unix path but prepends cwd to Windows
        # drive paths. Correct provenance only, after native label sampling.
        data.uns["bin2cell"]["labels_npz_paths"]["smk_labels"] = str(mask_path)
        labels_key = "smk_labels"
    else:
        labels_key = config["labels_column"]
        if labels_key not in data.obs:
            raise ContractError("source label column missing")
    labels = data.obs[labels_key].to_numpy()
    if labels.dtype.kind not in "iu" or (labels < 0).any() or not (labels > 0).any():
        raise ContractError("labels must contain nonnegative integers and at least one nonzero cell")
    original_labels = labels.copy()
    if config.get("destripe", False):
        data.obs["n_counts"] = np.asarray(data.X.sum(axis=1)).ravel()
        b2c.destripe(data)
    if config.get("expand_distance_bins", 0) and (labels == 0).any():
        if int((labels > 0).sum()) < config.get("expansion_k", 4):
            raise ContractError("native label expansion has fewer seeded bins than its requested k")
        b2c.expand_labels(data, labels_key=labels_key, expanded_labels_key="smk_expanded",
            max_bin_distance=config["expand_distance_bins"], k=config.get("expansion_k", 4))
        labels_key = "smk_expanded"
    if "secondary_labels_npz" in config:
        secondary_path = Path(config["secondary_labels_npz"]).resolve()
        secondary_mask = sparse.load_npz(secondary_path)
        if (secondary_mask.ndim != 2 or not np.isfinite(secondary_mask.data).all()
                or (secondary_mask.data < 0).any()
                or not np.equal(secondary_mask.data, np.floor(secondary_mask.data)).all()):
            raise ContractError("secondary GEX segmentation must be a nonnegative integer sparse label image")
        if "array_check" not in data.uns.get("bin2cell", {}):
            b2c.check_array_coordinates(data)
        secondary_pixels = b2c.get_mpp_coords(data, basis="array", mpp=config["secondary_labels_mpp"])
        secondary_inside = ((secondary_pixels[:, 0] >= 0) & (secondary_pixels[:, 0] < secondary_mask.shape[0])
                            & (secondary_pixels[:, 1] >= 0) & (secondary_pixels[:, 1] < secondary_mask.shape[1]))
        secondary_outside = int((~secondary_inside).sum())
        if not secondary_inside.any():
            raise ContractError("all bins fall outside the GEX label image; verify array coordinates and mpp")
        b2c.insert_labels(data, secondary_path.as_posix(), basis="array", mpp=config["secondary_labels_mpp"],
                          labels_key="smk_secondary_labels")
        data.uns.setdefault("bin2cell", {}).setdefault("labels_npz_paths", {})["smk_secondary_labels"] = str(secondary_path)
        b2c.salvage_secondary_labels(data, primary_label=labels_key,
            secondary_label="smk_secondary_labels", labels_key="smk_joint_labels")
        labels_key = "smk_joint_labels"
    spatial_keys = ["spatial"]
    retained_spatial_key = config.get("labels_spatial_key", "spatial")
    if retained_spatial_key != "spatial" and retained_spatial_key in data.obsm:
        spatial_keys.append(retained_spatial_key)
    cells = b2c.bin_to_cell(data, labels_key=labels_key, spatial_keys=spatial_keys)
    final_labels = data.obs[labels_key].to_numpy()
    cell_ids = cells.obs_names.tolist()
    lookup = {int(label): i for i, label in enumerate(cells.obs["object_id"])}
    included = np.flatnonzero(final_labels > 0)
    grouping = sparse.csr_matrix((np.ones(len(included), dtype=bool),
        ([lookup[int(final_labels[i])] for i in included], included)), shape=(cells.n_obs, data.n_obs))
    raw_sum = grouping @ raw
    expected = grouping @ data.X
    difference = sparse.csr_matrix(cells.X) - expected
    if difference.nnz and not np.allclose(difference.data, 0, atol=1e-7, rtol=0):
        raise ContractError("native reconstructed expression differs from audited bin membership")
    cells.layers["raw_bin_counts"] = raw_sum.tocsr()
    cells.uns["spatialmapkit_input"] = {"platform": "visium_hd", "dataset_id": library,
        "spatial_unit": "cell", "coordinate_unit": "pixel", "coordinate_system": "original_full_resolution_image",
        "segmentation_provenance": "bin2cell_reconstructed", "native_version": "0.3.5", "bin_size_um": 2,
        "pixel_size_um_declared": config["pixel_size_um"], "labels_source": config["labels_source"],
        "labels_spatial_key": config.get("labels_spatial_key", "spatial"),
        "labels_image_mpp": config.get("labels_image_mpp"),
        "secondary_labels_source": config.get("secondary_labels_npz"),
        "secondary_labels_basis": "array" if "secondary_labels_npz" in config else None,
        "secondary_labels_mpp": config.get("secondary_labels_mpp"),
        "counts_semantics": "native_destriped_bin_sum" if config.get("destripe", False) else "original_bin_count_sum",
        "ground_truth_cell_boundaries": False}
    membership = pd.DataFrame({"bin_id": data.obs_names.tolist(), "original_label": original_labels,
        "final_label": final_labels, "cell_id": [str(int(v)) if v > 0 else "" for v in final_labels]})
    count = cells.obs["bin_count"].to_numpy()
    qc = {"total_bins": data.n_obs, "assigned_bins": len(included), "unassigned_bins": int((final_labels == 0).sum()),
        "bins_outside_mask": outside, "reconstructed_cells": cells.n_obs,
        "bins_per_cell_min": int(count.min()), "bins_per_cell_median": float(np.median(count)),
        "bins_per_cell_max": int(count.max()), "native_membership_count_sum_verified": True,
        "bins_outside_secondary_gex_mask": secondary_outside,
        "primary_assigned_bins": int((data.obs["smk_joint_labels_source"] == "primary").sum()) if "secondary_labels_npz" in config else int((final_labels > 0).sum()),
        "secondary_assigned_bins": int((data.obs["smk_joint_labels_source"] == "secondary").sum()) if "secondary_labels_npz" in config else 0,
        "ground_truth_boundary_accuracy": None}
    return cells, membership, qc


def execute_reconstruction(config):
    inspection = inspect_reconstruction(config)
    output = Path(config["output"])
    output.mkdir()
    write_json(output / "run_config.json", dict(config, code_version=code_identity()))
    write_json(output / "preflight.json", inspection)
    start = time.monotonic()
    try:
        bins = read_matrix(config["source"])
        cells, membership, qc = reconstruct_bins(bins, config)
        cells.write_h5ad(output / "spatial.h5ad")
        membership.to_csv(output / "bin_membership.csv", index=False)
        write_json(output / "reconstruction_qc.json", qc)
        report = {"status": "completed", "operation": "bin2cell_reconstruction", "native_version": "0.3.5",
            "elapsed_seconds": time.monotonic() - start, "qc": qc,
            "claim": "native aggregation with audited membership; reconstructed cells are not ground-truth boundaries"}
        write_json(output / "result.json", report)
        return report
    except Exception as exc:
        write_json(output / "failure.json", {"status": "failed", "error_type": type(exc).__name__, "message": str(exc)})
        raise
