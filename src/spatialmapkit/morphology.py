"""Coordinate-audited scaled H&E preparation through native Bin2cell."""
from importlib.metadata import version
import json
from pathlib import Path
import time

import anndata as ad
import numpy as np
from PIL import Image

from .data import matrix_storage
from .errors import ContractError
from .resources import Budget, preflight
from .workflow import code_identity, write_json


def load_scaled_he_config(path):
    path = Path(path).resolve()
    config = json.loads(path.read_text(encoding="utf-8"))
    required = {"schema_version", "source", "image", "output", "dataset_id", "coordinate_system",
                "registration_evidence", "pixel_size_um", "target_mpp"}
    allowed = required | {"buffer", "spatial_key", "budget"}
    if not isinstance(config, dict) or not required <= set(config) or set(config) - allowed:
        raise ContractError("scaled H&E config has missing or unknown fields")
    if config["schema_version"] != 1:
        raise ContractError("unsupported scaled H&E config schema")
    if any(not isinstance(config[key], str) or not config[key].strip()
           for key in ("dataset_id", "coordinate_system", "registration_evidence")):
        raise ContractError("dataset, coordinate system and registration evidence are required")
    for key in ("source", "image", "output"):
        if not isinstance(config[key], str) or not config[key]:
            raise ContractError(f"nonempty {key} path required")
        config[key] = str((path.parent / config[key]).resolve())
    for key in ("pixel_size_um", "target_mpp"):
        value = config[key]
        if not isinstance(value, (int, float)) or isinstance(value, bool) or not np.isfinite(value) or value <= 0:
            raise ContractError(f"{key} must be finite and positive")
        config[key] = float(value)
    buffer = config.get("buffer", 150)
    if not isinstance(buffer, int) or isinstance(buffer, bool) or buffer < 0:
        raise ContractError("buffer must be a nonnegative integer in source-image pixels")
    config["buffer"] = buffer
    spatial_key = config.get("spatial_key", "spatial_cropped_150_buffer")
    if not isinstance(spatial_key, str) or not spatial_key or spatial_key == "spatial":
        raise ContractError("scaled H&E requires a distinct named cropped spatial coordinate key")
    config["spatial_key"] = spatial_key
    Budget(**config.get("budget", {}))
    return config


def inspect_scaled_he(config):
    if version("bin2cell") != "0.3.5":
        raise ContractError("scaled H&E preparation requires pinned bin2cell==0.3.5")
    source, image_path, output = (Path(config[key]) for key in ("source", "image", "output"))
    if not source.is_file() or not image_path.is_file():
        raise ContractError("source H5AD and registered H&E image must exist")
    if output.exists() or not output.parent.is_dir():
        raise ContractError("scaled H&E output must be new with an existing parent")
    storage = matrix_storage(source)
    with Image.open(image_path) as image:
        width, height = image.size
        if width < 2 or height < 2 or getattr(image, "n_frames", 1) != 1:
            raise ContractError("scaled H&E requires a single two-dimensional registered image")
    backed = ad.read_h5ad(source, backed="r")
    try:
        if "spatial" not in backed.obsm:
            raise ContractError("source H5AD must retain registered x/y spatial coordinates")
        coords = np.asarray(backed.obsm["spatial"], dtype=float)
    finally:
        backed.file.close()
    if coords.shape != (storage["shape"][0], 2) or not np.isfinite(coords).all():
        raise ContractError("source H5AD spatial coordinates must be finite x/y pairs")
    inside = ((coords[:, 0] >= 0) & (coords[:, 0] < width)
              & (coords[:, 1] >= 0) & (coords[:, 1] < height))
    if not inside.any() or inside.mean() < 0.99:
        raise ContractError("registered H&E image must contain at least 99% of source bin coordinates")
    left = max(int(np.min(coords[:, 0])) - config["buffer"], 0)
    top = max(int(np.min(coords[:, 1])) - config["buffer"], 0)
    right = int(np.max(coords[:, 0])) + config["buffer"]
    bottom = int(np.max(coords[:, 1])) + config["buffer"]
    crop_width, crop_height = max(min(right, width) - left, 1), max(min(bottom, height) - top, 1)
    scale = config["pixel_size_um"] / config["target_mpp"]
    scaled_width, scaled_height = max(int(crop_width * scale), 1), max(int(crop_height * scale), 1)
    source_image_bytes = width * height * 3
    scaled_image_bytes = scaled_width * scaled_height * 3
    budget = Budget(**config.get("budget", {}))
    estimated = (storage["working_bytes"] + storage["shape"][0] * 2048
                 + source_image_bytes * 2 + scaled_image_bytes * 4 + 1024**3)
    check = preflight(estimated, budget, output.parent)
    return dict(check, bins=storage["shape"][0], features=storage["shape"][1],
        image_shape=[height, width, 3], source_coordinates_inside_image=int(inside.sum()),
        source_coordinates_outside_image=int((~inside).sum()), source_pixel_size_um=config["pixel_size_um"],
        target_mpp=config["target_mpp"], scale_factor=scale, crop_source_xyxy=[left, top, right, bottom],
        scaled_image_shape=[scaled_height, scaled_width, 3], native_version="0.3.5")


def execute_scaled_he(config):
    import bin2cell as b2c

    inspection = inspect_scaled_he(config)
    output = Path(config["output"])
    output.mkdir()
    write_json(output / "run_config.json", dict(config, code_version=code_identity()))
    write_json(output / "preflight.json", inspection)
    started = time.monotonic()
    try:
        data = ad.read_h5ad(config["source"])
        library = config["dataset_id"]
        image = b2c.load_image(config["image"])
        if "spatial" not in data.obsm or not np.isfinite(np.asarray(data.obsm["spatial"], dtype=float)).all():
            raise ContractError("source H5AD lost its registered spatial coordinates")
        if "spatial" not in data.uns:
            data.uns["spatial"] = {library: {}}
        if len(data.uns["spatial"]) != 1:
            raise ContractError("scaled H&E preparation requires one unambiguous image library")
        library = next(iter(data.uns["spatial"]))
        spatial = data.uns["spatial"][library]
        metadata = spatial.setdefault("metadata", {})
        existing_image = metadata.get("source_image_path")
        if existing_image and Path(existing_image).resolve() != Path(config["image"]).resolve():
            raise ContractError("H5AD source image metadata contradicts the declared registered H&E image")
        metadata["source_image_path"] = config["image"]
        spatial.setdefault("images", {})["hires"] = image
        factors = spatial.setdefault("scalefactors", {})
        if "microns_per_pixel" in factors and not np.isclose(factors["microns_per_pixel"], config["pixel_size_um"]):
            raise ContractError("H5AD and config source-image pixel calibrations disagree")
        if "tissue_hires_scalef" in factors and not np.isclose(factors["tissue_hires_scalef"], 1.0):
            raise ContractError("source image coordinates must match the H5AD spatial coordinate scale")
        factors["microns_per_pixel"] = config["pixel_size_um"]
        factors["tissue_hires_scalef"] = 1.0
        factors.setdefault("spot_diameter_fullres", 2 / config["pixel_size_um"])

        crop = b2c.get_crop(data, basis="spatial", spatial_key="spatial", mpp=None,
                            buffer=config["buffer"])
        scale = b2c.mpp_to_scalef(data, mpp=config["target_mpp"])
        image_path = output / "scaled_he.tiff"
        b2c.scaled_he_image(data, mpp=config["target_mpp"], crop=True, buffer=config["buffer"],
            spatial_cropped_key=config["spatial_key"], store=False, save_path=str(image_path))
        with Image.open(image_path) as scaled_image:
            scaled_width, scaled_height = scaled_image.size
        if config["spatial_key"] not in data.obsm:
            raise ContractError("native scaled H&E did not retain cropped coordinates")
        transform = {"schema_version": 1, "native": "bin2cell==0.3.5 scaled_he_image/get_mpp_coords",
            "source_image": config["image"], "source_coordinate_system": config["coordinate_system"],
            "registration_evidence": config["registration_evidence"], "source_pixel_size_um": config["pixel_size_um"],
            "target_mpp": config["target_mpp"], "scale_factor": scale,
            "crop_xyxy_source_pixels": [int(value) for value in crop],
            "spatial_key": config["spatial_key"], "axis_order": "image rows=y, columns=x; stored coordinates=x,y",
            "image_shape": [scaled_height, scaled_width], "coordinate_transform":
                "scaled_xy=(source_xy-crop_left_top)*(source_pixel_size_um/target_mpp); bin2cell native integer conversion",
            "source_bin_count": int(data.n_obs)}
        data.uns["spatialmapkit_scaled_he"] = transform
        data.write_h5ad(output / "spatial.h5ad")
        write_json(output / "coordinate_transform.json", transform)
        report = {"status": "completed", "operation": "bin2cell_scaled_he_preparation",
            "native_version": "0.3.5", "elapsed_seconds": time.monotonic() - started,
            "source_bins": int(data.n_obs), "scaled_image_shape": [scaled_height, scaled_width, 3],
            "spatial_key": config["spatial_key"], "target_mpp": config["target_mpp"],
            "claim": "native Bin2cell scaled H&E image and matching cropped coordinates; source registration remains as declared"}
        write_json(output / "result.json", report)
        return report
    except Exception as exc:
        write_json(output / "failure.json", {"status": "failed", "error_type": type(exc).__name__, "message": str(exc)})
        raise
