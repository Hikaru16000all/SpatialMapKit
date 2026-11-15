"""Bounded file-based evaluation against declared instance annotations."""
import json
from pathlib import Path
import zipfile

import numpy as np
from scipy import sparse

from .errors import ContractError, ResourceLimit
from .resources import Budget, preflight
from .segmentation_metrics import instance_segmentation_metrics
from .workflow import code_identity, write_json


def load_segmentation_evaluation_config(config_path):
    path = Path(config_path).resolve()
    config = json.loads(path.read_text(encoding="utf-8"))
    required = {"schema_version", "prediction", "truth", "output", "truth_provenance", "coordinate_system"}
    allowed = required | {"ambiguous_mask", "iou_threshold", "memory_mib", "budget"}
    if not isinstance(config, dict) or not required <= set(config) or set(config) - allowed:
        raise ContractError("segmentation evaluation config has missing or unknown fields")
    if config["schema_version"] != 1:
        raise ContractError("unsupported segmentation evaluation schema")
    for key in ("truth_provenance", "coordinate_system"):
        if not isinstance(config[key], str) or not config[key].strip():
            raise ContractError(f"{key} must be a nonempty declaration")
    for key in ("prediction", "truth", "output", "ambiguous_mask"):
        if key in config:
            if not isinstance(config[key], str) or not config[key].strip():
                raise ContractError(f"{key} must be a nonempty path")
            config[key] = str((path.parent / config[key]).resolve())
    config.setdefault("iou_threshold", 0.5)
    threshold = config["iou_threshold"]
    if (not isinstance(threshold, (int, float)) or isinstance(threshold, bool)
            or not np.isfinite(threshold) or not 0 < threshold <= 1):
        raise ContractError("IoU threshold must be finite and in (0, 1]")
    config.setdefault("memory_mib", 512)
    if not isinstance(config["memory_mib"], int) or isinstance(config["memory_mib"], bool) or config["memory_mib"] < 64:
        raise ContractError("memory_mib must be an integer of at least 64")
    config.setdefault("budget", {"memory_gib": config["memory_mib"] / 1024,
        "disk_gib": 1, "threads": 1, "timeout_seconds": 1800, "max_output_gib": 1})
    Budget(**config["budget"])
    return config


def inspect_segmentation_evaluation(config):
    from PIL import Image

    prediction, truth, output = map(Path, (config["prediction"], config["truth"], config["output"]))
    inputs = [prediction, truth] + ([Path(config["ambiguous_mask"])] if "ambiguous_mask" in config else [])
    if not all(path.is_file() for path in inputs) or output.exists() or not output.parent.is_dir():
        raise ContractError("mask inputs must exist and output must be new under an existing directory")
    with np.load(prediction) as archive:
        shape = tuple(int(value) for value in archive["shape"])
    if len(shape) != 2 or any(value <= 0 for value in shape):
        raise ContractError("prediction must be a nonempty 2-D sparse label mask")
    for path in inputs[1:]:
        with Image.open(path) as image:
            if image.size != (shape[1], shape[0]) or getattr(image, "n_frames", 1) != 1:
                raise ContractError("truth and ambiguous mask must be single-frame images aligned to prediction")
    with zipfile.ZipFile(prediction) as archive:
        sparse_bytes = sum(item.file_size for item in archive.infolist())
    estimate = int(shape[0] * shape[1] * 256 + sparse_bytes + 64 * 1024**2)
    if estimate > config["memory_mib"] * 1024**2:
        raise ResourceLimit("instance-mask evaluation exceeds declared memory_mib estimate")
    return dict(preflight(estimate, Budget(**config["budget"]), output.parent),
        mask_shape_yx=list(shape), estimated_working_bytes=estimate,
        registration_verified=False, truth_independence_verified=False)


def execute_segmentation_evaluation(config):
    from PIL import Image

    inspection = inspect_segmentation_evaluation(config)
    output = Path(config["output"])
    output.mkdir()
    write_json(output / "run_config.json", dict(config, code_version=code_identity()))
    write_json(output / "preflight.json", inspection)
    predicted = sparse.load_npz(config["prediction"]).toarray()
    with Image.open(config["truth"]) as image:
        observed = np.asarray(image).copy()
    valid = None
    if "ambiguous_mask" in config:
        with Image.open(config["ambiguous_mask"]) as image:
            ambiguous = np.asarray(image)
            if ambiguous.ndim != 2 or not np.issubdtype(ambiguous.dtype, np.integer):
                raise ContractError("ambiguous mask must be a 2-D integer image")
            valid = ambiguous == 0
    metrics = instance_segmentation_metrics(predicted, observed,
        iou_threshold=config["iou_threshold"], valid_mask=valid)
    result = {"status": "completed", "operation": "segmentation_instance_evaluation",
        "truth_provenance": config["truth_provenance"], "coordinate_system": config["coordinate_system"],
        "truth_independence_verified": False, "registration_verified": False, "metrics": metrics}
    write_json(output / "result.json", result)
    return result
