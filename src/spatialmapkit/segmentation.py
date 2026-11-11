"""Pinned native StarDist image segmentation, separate from expression mapping."""
from importlib.metadata import version
import json
from pathlib import Path
import time
import urllib.request
import zipfile
import stat

import numpy as np
from PIL import Image
from scipy import sparse

from .errors import ContractError
from .resources import Budget, preflight
from .workflow import code_identity, write_json

MODELS = {"2D_versatile_he": "YXC", "2D_versatile_fluo": "YX"}
MODEL_RELEASE = "https://github.com/stardist/stardist-models/releases/download/v0.1/"


def load_release_model(model_name, output):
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
    with urllib.request.urlopen(url, timeout=120) as response, archive_path.open("xb") as target:
        total = 0
        while block := response.read(1024**2):
            total += len(block)
            if total > 128 * 1024**2:
                raise ContractError("pretrained asset exceeds the fixed download allowance")
            target.write(block)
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
    allowed = required | {"pixel_size_um", "block_size", "min_overlap", "context", "prob_thresh", "nms_thresh", "budget"}
    if not isinstance(config, dict) or not required <= set(config) or set(config) - allowed:
        raise ContractError("segmentation config has missing or unknown fields")
    if config["schema_version"] != 1 or config["model"] not in MODELS or config["coordinate_unit"] != "pixel":
        raise ContractError("choose a supported native model and explicit image pixel coordinates")
    for key in ("dataset_id", "coordinate_system"):
        if not isinstance(config[key], str) or not config[key]:
            raise ContractError("dataset and coordinate system provenance required")
    for key in ("image", "output"):
        if not isinstance(config[key], str) or not config[key]:
            raise ContractError("image/output paths required")
        config[key] = str((path.parent / config[key]).resolve())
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
    for name, expected in (("bin2cell", "0.3.5"), ("stardist", "0.9.2"), ("tensorflow-cpu", "2.18.0")):
        if version(name) != expected:
            raise ContractError(f"native segmentation requires {name}=={expected}")
    output = Path(config["output"])
    if output.exists() or not output.parent.is_dir():
        raise ContractError("segmentation output must be new with an existing parent")
    with Image.open(config["image"]) as image:
        width, height = image.size
        channels = len(image.getbands())
    expected_channels = 3 if config["model"] == "2D_versatile_he" else 1
    if channels != expected_channels:
        raise ContractError("provide a single 2-D RGB H&E or single-channel fluorescence image matching the model")
    estimate = width * height * 32 + config["block_size"] ** 2 * 64 + 1024**3
    return dict(preflight(estimate, Budget(**config.get("budget", {})), output.parent),
                image_shape=[height, width, channels], native_axes=MODELS[config["model"]])


def execute_segmentation(config):
    inspection = inspect_segmentation(config)
    output = Path(config["output"])
    output.mkdir()
    write_json(output / "run_config.json", dict(config, code_version=code_identity()))
    write_json(output / "preflight.json", inspection)
    start = time.monotonic()
    try:
        import bin2cell as b2c
        model = load_release_model(config["model"], output)
        kwargs = {key: config[key] for key in ("prob_thresh", "nms_thresh") if key in config}
        b2c.stardist(config["image"], str(output / "labels.npz"), stardist_model=config["model"],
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
            "elapsed_seconds": time.monotonic() - start, "qc": qc,
            "coordinate_unit": "pixel", "coordinate_system": config["coordinate_system"],
            "claim": "native image segmentation only; mask quality and bin/molecule registration need separate validation"}
        write_json(output / "result.json", report)
        return report
    except Exception as exc:
        write_json(output / "failure.json", {"status": "failed", "error_type": type(exc).__name__, "message": str(exc)})
        raise
