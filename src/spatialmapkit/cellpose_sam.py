"""Bounded native Cellpose-SAM segmentation for a registered 2-D image plane."""
from importlib.metadata import PackageNotFoundError, version
import json
import os
from pathlib import Path
import urllib.request
import time
import xml.etree.ElementTree as ET

import numpy as np
from scipy import sparse

from .errors import ContractError
from .resources import Budget, preflight
from .workflow import code_identity, write_json

CELLPOSE_VERSION = "4.2.1"
CELLPOSE_MODEL = "cpsam_v2"
CELLPOSE_MODEL_REVISION = "b415529"
CELLPOSE_MODEL_URL = ("https://huggingface.co/mouseland/cellpose-sam/resolve/"
                      f"{CELLPOSE_MODEL_REVISION}/{CELLPOSE_MODEL}")
CELLPOSE_MODEL_MAX_BYTES = 2 * 1024**3


def load_cellpose_sam_config(path):
    path = Path(path).resolve()
    config = json.loads(path.read_text(encoding="utf-8"))
    required = {"schema_version", "image", "output", "dataset_id", "channel_index",
                "channel_name", "coordinate_system", "pixel_size_um"}
    allowed = required | {"device", "batch_size", "flow_threshold", "cellprob_threshold",
                         "min_size", "tile_overlap", "budget"}
    if not isinstance(config, dict) or not required <= set(config) or set(config) - allowed:
        raise ContractError("Cellpose-SAM config has missing or unknown fields")
    if config["schema_version"] != 1:
        raise ContractError("unsupported Cellpose-SAM config schema")
    for key in ("image", "output"):
        if not isinstance(config[key], str) or not config[key]:
            raise ContractError(f"{key} must be a nonempty path")
        config[key] = str((path.parent / config[key]).resolve())
    if (not isinstance(config["dataset_id"], str) or not config["dataset_id"]
            or not isinstance(config["coordinate_system"], str) or not config["coordinate_system"]):
        raise ContractError("dataset and image coordinate provenance are required")
    if (not isinstance(config["channel_index"], int) or isinstance(config["channel_index"], bool)
            or config["channel_index"] < 0 or not isinstance(config["channel_name"], str)
            or not config["channel_name"]):
        raise ContractError("channel index and channel name must be explicit")
    if (not isinstance(config["pixel_size_um"], (int, float))
            or isinstance(config["pixel_size_um"], bool) or not np.isfinite(config["pixel_size_um"])
            or config["pixel_size_um"] <= 0):
        raise ContractError("pixel_size_um must be finite and positive")
    config.setdefault("device", "auto")
    config.setdefault("batch_size", 8)
    config.setdefault("flow_threshold", 0.4)
    config.setdefault("cellprob_threshold", 0.0)
    config.setdefault("min_size", 15)
    config.setdefault("tile_overlap", 0.1)
    if config["device"] not in {"auto", "cpu", "cuda"}:
        raise ContractError("device must be auto, cpu or cuda")
    if (not isinstance(config["batch_size"], int) or isinstance(config["batch_size"], bool)
            or config["batch_size"] < 1 or not isinstance(config["min_size"], int)
            or isinstance(config["min_size"], bool) or config["min_size"] < 1):
        raise ContractError("batch_size and min_size must be positive integers")
    for key, low, high in (("flow_threshold", 0, 10), ("cellprob_threshold", -10, 10),
                           ("tile_overlap", 0, 0.5)):
        value = config[key]
        if (not isinstance(value, (int, float)) or isinstance(value, bool)
                or not np.isfinite(value) or not low <= value <= high):
            raise ContractError(f"{key} is outside its valid range")
    Budget(**config.get("budget", {}))
    return config


def _inspect_ome_plane(config):
    import tifffile

    image_path = Path(config["image"])
    if not image_path.is_file():
        raise ContractError("Cellpose-SAM source OME-TIFF does not exist")
    with tifffile.TiffFile(image_path) as tif:
        if not tif.is_ome or tif.ome_metadata is None or len(tif.series) != 1:
            raise ContractError("Cellpose-SAM requires one OME-TIFF image series")
        pixels = ET.fromstring(tif.ome_metadata).find(".//{*}Pixels")
        if pixels is None:
            raise ContractError("OME-TIFF lacks image Pixels metadata")
        dims = {key: int(pixels.attrib[key]) for key in ("SizeX", "SizeY", "SizeC", "SizeZ", "SizeT")}
        channels = pixels.findall("{*}Channel")
        index = config["channel_index"]
        if (dims["SizeZ"] != 1 or dims["SizeT"] != 1 or dims["SizeC"] != len(channels)
                or dims["SizeC"] != len(tif.pages) or index >= dims["SizeC"]):
            raise ContractError("Cellpose-SAM accepts one 2-D plane for an explicit OME channel")
        if channels[index].attrib.get("Name") != config["channel_name"]:
            raise ContractError("selected channel name differs from the OME channel metadata")
        page = tif.pages[index]
        if tuple(page.shape) != (dims["SizeY"], dims["SizeX"]):
            raise ContractError("selected OME channel page does not match the declared XY geometry")
        if not page.is_memmappable:
            raise ContractError("selected OME page is not directly memmappable")
        if str(page.dtype) not in {"uint8", "uint16", "float32"}:
            raise ContractError("selected OME plane must use uint8, uint16 or float32 pixels")
        metadata_pixel_size = pixels.attrib.get("PhysicalSizeX")
        metadata_y = pixels.attrib.get("PhysicalSizeY")
        for axis, value in (("X", metadata_pixel_size), ("Y", metadata_y)):
            unit = pixels.attrib.get(f"PhysicalSize{axis}Unit", "µm")
            if value and unit not in {"µm", "um", "micrometer", "micrometre"}:
                raise ContractError("OME physical pixel sizes must be declared in micrometres")
            if value and not np.isclose(float(value), config["pixel_size_um"], rtol=1e-4):
                raise ContractError(f"declared pixel size differs from OME PhysicalSize{axis}")
        return {"width": dims["SizeX"], "height": dims["SizeY"], "shape_yx": [dims["SizeY"], dims["SizeX"]],
                "dtype": str(page.dtype), "channel_index_zero_based": index,
                "channel_name": config["channel_name"], "pixel_size_x_um": metadata_pixel_size,
                "pixel_size_y_um": pixels.attrib.get("PhysicalSizeY"),
                "identity_transform": True, "source_page_memmappable": True}


def inspect_cellpose_sam(config):
    try:
        installed_version = version("cellpose")
    except PackageNotFoundError as exc:
        raise ContractError("install the optional cellpose-sam dependency before inspecting this operation") from exc
    if installed_version != CELLPOSE_VERSION:
        raise ContractError(f"Cellpose-SAM requires cellpose=={CELLPOSE_VERSION}")
    output = Path(config["output"])
    if output.exists() or not output.parent.is_dir():
        raise ContractError("Cellpose-SAM output must be new with an existing parent")
    image = _inspect_ome_plane(config)
    pixels = image["width"] * image["height"]
    # Input, Cellpose tile normalization/flow intermediates, dense labels and
    # sparse conversion coexist during this route; this is a conservative cap.
    estimate = int(pixels * 32 + config["batch_size"] * 256 * 256 * 16 + 1024**3)
    budget = Budget(**config.get("budget", {}))
    return dict(preflight(estimate, budget, output.parent), image=image,
                model=CELLPOSE_MODEL, model_package_version=CELLPOSE_VERSION,
                model_revision=CELLPOSE_MODEL_REVISION,
                model_weights_cache=str(output / "model_assets" / CELLPOSE_MODEL),
                segmentation_output=str(output / "labels.npz"),
                output_limit_bytes=int(budget.max_output_gib * 1024**3))


def execute_cellpose_sam(config):
    inspection = inspect_cellpose_sam(config)
    output = Path(config["output"])
    output.mkdir()
    write_json(output / "run_config.json", dict(config, model=CELLPOSE_MODEL,
               code_version=code_identity()))
    write_json(output / "preflight.json", inspection)
    started = time.monotonic()
    try:
        os.environ["CELLPOSE_LOCAL_MODELS_PATH"] = str(output / "cellpose_model_cache")
        import tifffile
        import torch
        from cellpose import models

        torch.set_num_threads(Budget(**config.get("budget", {})).threads)
        cuda_available = bool(torch.cuda.is_available())
        if config["device"] == "cuda" and not cuda_available:
            raise ContractError("CUDA was requested but is unavailable in this Cellpose environment")
        device = torch.device("cuda" if config["device"] == "cuda" or
                              (config["device"] == "auto" and cuda_available) else "cpu")
        image = tifffile.memmap(config["image"], page=config["channel_index"], mode="r")
        assets = output / "model_assets"
        assets.mkdir()
        model_path = assets / CELLPOSE_MODEL
        downloaded_bytes = 0
        if not model_path.exists():
            with urllib.request.urlopen(CELLPOSE_MODEL_URL, timeout=120) as response:
                declared = response.headers.get("Content-Length")
                if declared and int(declared) > CELLPOSE_MODEL_MAX_BYTES:
                    raise ContractError("pinned Cellpose-SAM weights exceed the 2 GiB download limit")
                with model_path.open("xb") as target:
                    while block := response.read(1024 * 1024):
                        downloaded_bytes += len(block)
                        if downloaded_bytes > CELLPOSE_MODEL_MAX_BYTES:
                            raise ContractError("pinned Cellpose-SAM weights exceed the 2 GiB download limit")
                        target.write(block)
            if declared and downloaded_bytes != int(declared):
                raise ContractError("downloaded Cellpose-SAM weight size differs from the server declaration")
            write_json(assets / "model_source.json", {"model": CELLPOSE_MODEL,
                "revision": CELLPOSE_MODEL_REVISION, "url": CELLPOSE_MODEL_URL,
                "downloaded_bytes": downloaded_bytes, "license": "BSD-3-Clause",
                "redistributed": False})
        else:
            model_source = json.loads((assets / "model_source.json").read_text(encoding="utf-8"))
            if (model_source.get("model") != CELLPOSE_MODEL
                    or model_source.get("revision") != CELLPOSE_MODEL_REVISION
                    or model_source.get("url") != CELLPOSE_MODEL_URL
                    or model_source.get("downloaded_bytes") != model_path.stat().st_size):
                raise ContractError("cached Cellpose-SAM weights lack matching pinned provenance")
        model = models.CellposeModel(gpu=device.type == "cuda", pretrained_model=str(model_path),
                                     device=device)
        masks, *_ = model.eval(image, batch_size=config["batch_size"], channels=None,
            channel_axis=None, normalize=True, flow_threshold=config["flow_threshold"],
            cellprob_threshold=config["cellprob_threshold"], do_3D=False,
            min_size=config["min_size"], tile_overlap=config["tile_overlap"], bsize=256)
        if (not isinstance(masks, np.ndarray) or masks.shape != image.shape
                or not np.issubdtype(masks.dtype, np.integer) or masks.min(initial=0) < 0
                or masks.max(initial=0) > np.iinfo(np.int32).max):
            raise ContractError("Cellpose-SAM returned invalid instance labels or image geometry")
        label_matrix = sparse.csr_matrix(masks.astype(np.int32, copy=False))
        object_count = int(np.unique(label_matrix.data).size)
        labels_path = output / "labels.npz"
        sparse.save_npz(labels_path, label_matrix, compressed=True)
        result = {"status": "completed", "operation": "cellpose_sam_segmentation",
            "dataset_id": config["dataset_id"], "model": CELLPOSE_MODEL,
            "model_revision": CELLPOSE_MODEL_REVISION,
            "model_source_url": CELLPOSE_MODEL_URL,
            "model_license": "BSD-3-Clause",
            "upstream_training_data_notice": "Cellpose states that its models were trained on CC-BY-NC data; review intended use",
            "cellpose_version": version("cellpose"), "torch_version": torch.__version__,
            "device": str(device), "device_name": torch.cuda.get_device_name(device) if device.type == "cuda" else "CPU",
            "channel": {key: inspection["image"][key] for key in
                        ("channel_index_zero_based", "channel_name", "shape_yx", "dtype", "pixel_size_x_um", "pixel_size_y_um")},
            "objects": object_count, "assigned_pixels": int(label_matrix.nnz),
            "image_pixels": int(masks.size), "labels": str(labels_path),
            "elapsed_seconds": time.monotonic() - started,
            "boundary_accuracy": None, "ground_truth_used": False,
            "claim": "Cellpose-SAM instance segmentation; automated labels are not independent boundary truth"}
        write_json(output / "result.json", result)
        return result
    except Exception as exc:
        write_json(output / "failure.json", {"status": "failed", "error_type": type(exc).__name__,
                   "message": str(exc)})
        raise
