"""Pinned native StarDist image segmentation, separate from expression mapping."""
from importlib.metadata import version
import json
from pathlib import Path
import time
import urllib.request
import zipfile
import stat
import shutil
import xml.etree.ElementTree as ET

import numpy as np
from PIL import Image
from scipy import sparse

from .errors import ContractError, ResourceLimit
from .resources import Budget, preflight
from .workflow import code_identity, write_json

MODELS = {"2D_versatile_he": "YXC", "2D_versatile_fluo": "YX"}
MODEL_RELEASE = "https://github.com/stardist/stardist-models/releases/download/v0.1/"


def fetch_model_bundle(model_name, directory, *, timeout_seconds=180):
    """Prepare a fixed-release asset for offline/server reuse without TensorFlow."""
    if model_name not in MODELS:
        raise ContractError("unsupported pretrained model")
    if not isinstance(timeout_seconds, int) or isinstance(timeout_seconds, bool) or timeout_seconds <= 0:
        raise ContractError("model download time budget must be a positive integer")
    root = Path(directory).resolve()
    if root.exists():
        raise ContractError("model bundle destination already exists")
    if not root.parent.is_dir():
        raise ContractError("model bundle parent must exist")
    root.mkdir()
    url = MODEL_RELEASE + "python_" + model_name + ".zip"
    start, total = time.monotonic(), 0
    try:
        with urllib.request.urlopen(url, timeout=min(timeout_seconds, 120)) as response, (root / "model.zip").open("xb") as target:
            while block := response.read(64 * 1024):
                if time.monotonic() - start > timeout_seconds:
                    raise ContractError("model asset download exceeded its declared time budget")
                total += len(block)
                if total > 128 * 1024**2:
                    raise ContractError("pretrained asset exceeds the fixed download allowance")
                target.write(block)
        with zipfile.ZipFile(root / "model.zip") as archive:
            if sum(member.file_size for member in archive.infolist()) > 256 * 1024**2:
                raise ContractError("pretrained asset exceeds expansion allowance")
        source = {"schema_version": 1, "model": model_name, "release": "v0.1", "url": url,
                  "downloaded_bytes": total, "state": "downloaded", "upstream_weights_modified": False}
        write_json(root / "source.json", source)
        return dict(source, model_bundle=str(root))
    except Exception as exc:
        write_json(root / "failure.json", {"error_type": type(exc).__name__, "message": str(exc)})
        raise


def load_release_model(model_name, output, prepared_bundle=None):
    """Load the fixed upstream model archive through the supported custom-model API.

    No file hashing, model rewriting, native objective or threshold changes.
    Assets stay in the supervised output tree and are not redistributed in source.
    """
    from stardist.models import StarDist2D
    from csbdeep.models.pretrained import get_model_details
    url = MODEL_RELEASE + "python_" + model_name + ".zip"
    _, _, registered = get_model_details(StarDist2D, model_name)
    if registered["url"] != url:
        raise ContractError("pinned native registry does not match the declared release asset")
    assets = Path(output) / "model_assets"
    assets.mkdir()
    archive_path = assets / (model_name + ".zip")
    if prepared_bundle is not None:
        bundle = Path(prepared_bundle)
        source = json.loads((bundle / "source.json").read_text(encoding="utf-8"))
        if (source.get("model") != model_name or source.get("url") != url or source.get("release") != "v0.1"
                or source.get("state") != "downloaded" or source.get("upstream_weights_modified") is not False):
            raise ContractError("prepared model bundle does not declare the requested fixed release")
        total = (bundle / "model.zip").stat().st_size
        if total != source.get("downloaded_bytes") or total > 128 * 1024**2:
            raise ContractError("prepared model asset size differs from its source record")
        shutil.copyfile(bundle / "model.zip", archive_path)
    else:
        bundle = fetch_model_bundle(model_name, assets / "download")
        total = bundle["downloaded_bytes"]
        shutil.copyfile(Path(bundle["model_bundle"]) / "model.zip", archive_path)
    unpacked = assets / model_name
    unpacked.mkdir()
    with zipfile.ZipFile(archive_path) as archive:
        if sum(member.file_size for member in archive.infolist()) > 256 * 1024**2:
            raise ContractError("pretrained asset exceeds the fixed expansion allowance")
        for member in archive.infolist():
            resolved = (unpacked / member.filename).resolve()
            if (not resolved.is_relative_to(unpacked.resolve()) or "\\" in member.filename
                    or stat.S_ISLNK(member.external_attr >> 16)):
                raise ContractError("pretrained archive contains an unsafe member")
        archive.extractall(unpacked)
        members = archive.namelist()
    configs = list(unpacked.rglob("config.json"))
    if len(configs) != 1:
        raise ContractError("pretrained archive has ambiguous model configuration")
    model_path = configs[0].parent
    model = StarDist2D(config=None, name=model_path.name, basedir=str(model_path.parent))
    model.basedir = None
    write_json(assets / "asset_manifest.json", {"model": model_name, "release": "v0.1", "url": url,
        "downloaded_bytes": total, "archive_members": members, "upstream_weights_modified": False})
    return model


def load_segmentation_config(path):
    path = Path(path).resolve()
    config = json.loads(path.read_text(encoding="utf-8"))
    required = {"schema_version", "image", "output", "dataset_id", "model", "coordinate_system", "coordinate_unit"}
    allowed = required | {"pixel_size_um", "block_size", "min_overlap", "context", "prob_thresh", "nms_thresh", "budget", "prepared_model_bundle", "image_channel_index", "image_channel_name"}
    if not isinstance(config, dict) or not required <= set(config) or set(config) - allowed:
        raise ContractError("segmentation config has missing or unknown fields")
    if config["schema_version"] != 1 or config["model"] not in MODELS or config["coordinate_unit"] != "pixel":
        raise ContractError("choose a supported native model and explicit image pixel coordinates")
    for key in ("dataset_id", "coordinate_system"):
        if not isinstance(config[key], str) or not config[key]:
            raise ContractError("dataset and coordinate system provenance required")
    channel_fields = ("image_channel_index", "image_channel_name")
    if any(key in config for key in channel_fields):
        if not all(key in config for key in channel_fields):
            raise ContractError("multichannel image selection requires both zero-based index and metadata name")
        if (not isinstance(config["image_channel_index"], int) or isinstance(config["image_channel_index"], bool)
                or config["image_channel_index"] < 0 or not isinstance(config["image_channel_name"], str)
                or not config["image_channel_name"]):
            raise ContractError("image channel index and metadata name are invalid")
        if config["model"] != "2D_versatile_fluo":
            raise ContractError("explicit OME channel extraction is supported only by the single-channel fluorescence model")
    for key in ("image", "output"):
        if not isinstance(config[key], str) or not config[key]:
            raise ContractError("image/output paths required")
        config[key] = str((path.parent / config[key]).resolve())
    if "prepared_model_bundle" in config:
        if not isinstance(config["prepared_model_bundle"], str) or not config["prepared_model_bundle"]:
            raise ContractError("prepared_model_bundle must be a nonempty directory path")
        config["prepared_model_bundle"] = str((path.parent / config["prepared_model_bundle"]).resolve())
    for key, default in (("block_size", 4096), ("min_overlap", 128), ("context", 128)):
        value = config.setdefault(key, default)
        if not isinstance(value, int) or isinstance(value, bool) or value < 0:
            raise ContractError(f"{key} must be a nonnegative integer")
    if config["block_size"] <= 2 * config["context"] + config["min_overlap"]:
        raise ContractError("block_size must exceed twice context plus overlap")
    for key in ("prob_thresh", "nms_thresh"):
        if key in config and (not isinstance(config[key], (int, float)) or isinstance(config[key], bool)
                              or not np.isfinite(config[key]) or not 0 <= config[key] <= 1):
            raise ContractError("segmentation thresholds must be finite in [0, 1]")
    if "pixel_size_um" in config and (not isinstance(config["pixel_size_um"], (int, float))
            or not np.isfinite(config["pixel_size_um"]) or config["pixel_size_um"] <= 0):
        raise ContractError("pixel_size_um must be positive when supplied")
    Budget(**config.get("budget", {}))
    return config


def inspect_segmentation(config):
    for name, expected in (("bin2cell", "0.3.5"), ("stardist", "0.9.2"), ("csbdeep", "0.8.2"), ("tensorflow-cpu", "2.18.0")):
        if version(name) != expected:
            raise ContractError(f"native segmentation requires {name}=={expected}")
    output = Path(config["output"])
    if output.exists() or not output.parent.is_dir():
        raise ContractError("segmentation output must be new with an existing parent")
    channel_info = None
    if "image_channel_index" in config:
        import tifffile
        with tifffile.TiffFile(config["image"]) as image:
            if not image.is_ome or image.ome_metadata is None or len(image.series) != 1:
                raise ContractError("explicit channel selection requires a single-series OME-TIFF")
            root = ET.fromstring(image.ome_metadata)
            pixels = root.find(".//{*}Pixels")
            if pixels is None:
                raise ContractError("OME-TIFF lacks Pixels metadata")
            sizes = {key: int(pixels.attrib[key]) for key in ("SizeX", "SizeY", "SizeC", "SizeZ", "SizeT")}
            channels_meta = pixels.findall("{*}Channel")
            index = config["image_channel_index"]
            if (sizes["SizeZ"] != 1 or sizes["SizeT"] != 1 or len(channels_meta) != sizes["SizeC"]
                    or len(image.pages) != sizes["SizeC"] or index >= len(channels_meta)):
                raise ContractError("only one 2-D OME plane per declared channel is supported")
            channel_name = channels_meta[index].attrib.get("Name")
            if channel_name != config["image_channel_name"]:
                raise ContractError("selected channel name does not match OME metadata at the requested index")
            page = image.pages[index]
            if tuple(page.shape) != (sizes["SizeY"], sizes["SizeX"]):
                raise ContractError("selected OME page geometry differs from declared XY dimensions")
            width, height = sizes["SizeX"], sizes["SizeY"]
            channels = 1
            channel_info = {"index_zero_based": index, "name": channel_name, "shape_yx": [height, width],
                "dtype": str(page.dtype), "pixel_size_x_um": pixels.attrib.get("PhysicalSizeX"),
                "pixel_size_y_um": pixels.attrib.get("PhysicalSizeY"), "source_page_memmappable": bool(page.is_memmappable)}
            if not page.is_memmappable:
                raise ContractError("selected OME plane is not directly memory-mappable; refusing implicit full-plane decode")
    else:
        # This is header-only metadata access. Large declared images are
        # admitted only after the explicit memory/disk preflight below; the
        # default Pillow decompression-bomb threshold is lower than valid
        # server-scale image inputs supported by the bounded worker.
        max_image_pixels = Image.MAX_IMAGE_PIXELS
        try:
            Image.MAX_IMAGE_PIXELS = None
            with Image.open(config["image"]) as image:
                width, height = image.size
                channels = len(image.getbands())
        finally:
            Image.MAX_IMAGE_PIXELS = max_image_pixels
    expected_channels = 3 if config["model"] == "2D_versatile_he" else 1
    if channels != expected_channels:
        raise ContractError("provide a single 2-D RGB H&E or single-channel fluorescence image matching the model")
    if config["block_size"] > min(width, height):
        raise ContractError("segmentation block_size must not exceed either image dimension")
    estimate = width * height * 32 + config["block_size"] ** 2 * 64 + 1024**3
    budget = Budget(**config.get("budget", {}))
    result = preflight(estimate, budget, output.parent)
    extracted_bytes = 0
    if channel_info is not None:
        extracted_bytes = width * height * int(np.dtype(channel_info["dtype"]).itemsize)
        free = shutil.disk_usage(output.parent).free
        if free < extracted_bytes + budget.disk_gib * 1024**3:
            raise ResourceLimit("insufficient disk for lossless selected-channel staging plus declared reserve")
        if extracted_bytes > budget.max_output_gib * 1024**3:
            raise ResourceLimit("selected-channel staging exceeds declared output budget")
    return dict(result, image_shape=[height, width, channels], native_axes=MODELS[config["model"]],
                selected_ome_channel=channel_info, selected_channel_staging_bytes=extracted_bytes,
                image_resampling=False)


def execute_segmentation(config):
    inspection = inspect_segmentation(config)
    output = Path(config["output"])
    output.mkdir()
    write_json(output / "run_config.json", dict(config, code_version=code_identity()))
    write_json(output / "preflight.json", inspection)
    start = time.monotonic()
    try:
        import bin2cell as b2c
        image_path = config["image"]
        if "image_channel_index" in config:
            import tifffile
            image_path = str(output / "selected_channel.tif")
            channel = tifffile.memmap(config["image"], page=config["image_channel_index"], mode="r")
            tifffile.imwrite(image_path, channel, photometric="minisblack", metadata=None,
                             compression=None, rowsperstrip=256)
            staged_image = tifffile.memmap(image_path, mode="r")
            for row_start in range(0, channel.shape[0], 256):
                row_stop = min(channel.shape[0], row_start + 256)
                if not np.array_equal(channel[row_start:row_stop], staged_image[row_start:row_stop]):
                    raise ContractError("selected-channel TIFF differs from the source OME plane")
            staged = {"path": image_path, "source_path": config["image"],
                "channel_index_zero_based": config["image_channel_index"], "channel_name": config["image_channel_name"],
                "pixel_values_preserved": True, "pixel_geometry_preserved": True,
                "source_pixel_size_x_um": inspection["selected_ome_channel"]["pixel_size_x_um"],
                "source_pixel_size_y_um": inspection["selected_ome_channel"]["pixel_size_y_um"],
                "coordinate_transform": "identity; no crop, rotation, resampling or registration applied",
                "upstream_loader": "Bin2cell 0.3.5 OpenCV image loader; native 8-bit conversion and percentile normalization are unchanged"}
            write_json(output / "selected_channel.json", staged)
        model = load_release_model(config["model"], output, config.get("prepared_model_bundle"))
        kwargs = {key: config[key] for key in ("prob_thresh", "nms_thresh") if key in config}
        b2c.stardist(image_path, str(output / "labels.npz"), stardist_model=config["model"],
            model=model, model_axes=MODELS[config["model"]], block_size=config["block_size"],
            min_overlap=config["min_overlap"], context=config["context"], **kwargs)
        mask = sparse.load_npz(output / "labels.npz")
        if mask.shape != tuple(inspection["image_shape"][:2]) or not np.isfinite(mask.data).all() or (mask.data < 0).any():
            raise ContractError("native segmentation mask has invalid geometry/values")
        labels, sizes = np.unique(mask.data[mask.data > 0], return_counts=True)
        qc = {"objects": len(labels), "assigned_pixels": int(sizes.sum()), "image_pixels": int(mask.shape[0] * mask.shape[1]),
              "area_pixels_min": int(sizes.min()) if len(sizes) else None,
              "area_pixels_median": float(np.median(sizes)) if len(sizes) else None,
              "area_pixels_max": int(sizes.max()) if len(sizes) else None,
              "boundary_accuracy": None, "ground_truth_used": False}
        write_json(output / "segmentation_qc.json", qc)
        report = {"status": "completed", "operation": "native_stardist_segmentation", "model": config["model"],
            "bin2cell_version": "0.3.5", "stardist_version": "0.9.2", "tensorflow_cpu_version": "2.18.0",
            "csbdeep_version": "0.8.2",
            "elapsed_seconds": time.monotonic() - start, "qc": qc,
            "coordinate_unit": "pixel", "coordinate_system": config["coordinate_system"],
            "selected_ome_channel": inspection["selected_ome_channel"],
            "claim": "native image segmentation only; mask quality and bin/molecule registration need separate validation"}
        write_json(output / "result.json", report)
        return report
    except Exception as exc:
        write_json(output / "failure.json", {"status": "failed", "error_type": type(exc).__name__, "message": str(exc)})
        raise
