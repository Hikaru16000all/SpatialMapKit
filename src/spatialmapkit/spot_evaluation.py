"""Bounded, MCP-registerable Space Ranger spot/segmentation overlap evaluation."""
import json
from pathlib import Path

import numpy as np
from scipy import sparse

from .errors import ContractError, ResourceLimit
from .resources import Budget, preflight
from .segmentation_spots import evaluate_visium_spot_labels
from .workflow import code_identity, write_json


def load_spot_evaluation_config(config_path):
    path = Path(config_path).resolve()
    config = json.loads(path.read_text(encoding="utf-8"))
    required = {"schema_version", "labels", "positions", "scalefactors", "output"}
    allowed = required | {"block_spots", "memory_mib", "budget"}
    if not isinstance(config, dict) or not required <= set(config) or set(config) - allowed:
        raise ContractError("spot-overlap config has missing or unknown fields")
    if config["schema_version"] != 1:
        raise ContractError("unsupported spot-overlap config version")
    for key in ("labels", "positions", "scalefactors", "output"):
        if not isinstance(config[key], str) or not config[key]:
            raise ContractError(f"{key} path must be a nonempty string")
        config[key] = str((path.parent / config[key]).resolve())
    config.setdefault("block_spots", 128)
    config.setdefault("memory_mib", 512)
    if (not isinstance(config["block_spots"], int) or isinstance(config["block_spots"], bool)
            or config["block_spots"] < 1 or not isinstance(config["memory_mib"], int)
            or isinstance(config["memory_mib"], bool) or config["memory_mib"] < 64):
        raise ContractError("block_spots or memory_mib is invalid")
    config.setdefault("budget", {"memory_gib": config["memory_mib"] / 1024,
        "disk_gib": 1, "threads": 1, "timeout_seconds": 1800, "max_output_gib": 2})
    Budget(**config["budget"])
    return config


def inspect_spot_evaluation(config):
    labels_path, positions_path, scales_path, output = map(Path,
        (config["labels"], config["positions"], config["scalefactors"], config["output"]))
    if not labels_path.is_file() or not positions_path.is_file() or not scales_path.is_file():
        raise ContractError("labels, Space Ranger positions and scalefactors must exist")
    if output.exists() or not output.parent.is_dir():
        raise ContractError("spot-overlap output directory must be new with an existing parent")
    with np.load(labels_path) as archive:
        shape = tuple(int(value) for value in archive["shape"])
    if len(shape) != 2:
        raise ContractError("segmentation labels must be a 2-D sparse matrix")
    factors = json.loads(scales_path.read_text(encoding="utf-8"))
    diameter = factors.get("spot_diameter_fullres")
    if not isinstance(diameter, (int, float)) or not np.isfinite(diameter) or diameter <= 0:
        raise ContractError("scalefactors must declare a positive full-resolution spot diameter")
    import zipfile
    with zipfile.ZipFile(labels_path) as archive:
        label_arrays = sum(info.file_size for info in archive.infolist()
            if info.filename.split("/")[-1].split(".")[0] in {"data", "indices", "indptr"})
    memory_mib = config["memory_mib"]
    estimate = int(label_arrays + min(shape[0], int(np.ceil(diameter)) + 2) * shape[1] * 8
        + config["block_spots"] * 4096 + positions_path.stat().st_size * 8 + 64 * 1024**2)
    budget = Budget(**config["budget"])
    if estimate > memory_mib * 1024**2:
        raise ResourceLimit("spot-label aggregation estimate exceeds declared memory_mib")
    return dict(preflight(estimate, budget, output.parent), labels_shape_yx=list(shape),
        spot_diameter_fullres_pixels=float(diameter), block_spots=config["block_spots"],
        max_input_working_bytes=memory_mib * 1024**2)


def execute_spot_evaluation(config):
    inspection = inspect_spot_evaluation(config)
    output = Path(config["output"])
    output.mkdir()
    write_json(output / "run_config.json", dict(config, code_version=code_identity()))
    write_json(output / "preflight.json", inspection)
    result = evaluate_visium_spot_labels(config["labels"], config["positions"],
        config["scalefactors"], output / "summary.json", block_spots=config["block_spots"],
        memory_mib=config["memory_mib"])
    write_json(output / "result.json", dict(result,
        claim="spatial-overlap diagnostic only; no segmentation accuracy, cell identity, or biological truth claim"))
    return result
