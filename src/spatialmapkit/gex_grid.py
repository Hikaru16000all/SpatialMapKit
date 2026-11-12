"""Native Bin2cell Visium HD expression-grid image preparation."""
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


def load_gex_grid_config(path):
    path = Path(path).resolve()
    config = json.loads(path.read_text(encoding="utf-8"))
    required = {"schema_version", "source", "output", "dataset_id", "value_key", "mpp"}
    allowed = required | {"counts_key", "destripe", "destripe_quantile", "sigma", "budget"}
    if not isinstance(config, dict) or not required <= set(config) or set(config) - allowed:
        raise ContractError("GEX grid config has missing or unknown fields")
    if config["schema_version"] != 1:
        raise ContractError("unsupported GEX grid config schema")
    for key in ("source", "output"):
        if not isinstance(config[key], str) or not config[key]:
            raise ContractError(f"nonempty {key} path required")
        config[key] = str((path.parent / config[key]).resolve())
    for key in ("dataset_id", "value_key"):
        if not isinstance(config[key], str) or not config[key].strip():
            raise ContractError("dataset_id and value_key are required")
    config.setdefault("counts_key", "n_counts")
    config.setdefault("destripe", True)
    config.setdefault("destripe_quantile", 0.99)
    config.setdefault("sigma", 5.0)
    for key in ("counts_key",):
        if not isinstance(config[key], str) or not config[key]:
            raise ContractError(f"{key} must be a nonempty string")
    for key in ("mpp", "sigma", "destripe_quantile"):
        value = config[key]
        if not isinstance(value, (int, float)) or isinstance(value, bool) or not np.isfinite(value):
            raise ContractError(f"{key} must be a finite number")
    if config["mpp"] <= 0 or config["sigma"] < 0 or not 0 < config["destripe_quantile"] < 1:
        raise ContractError("mpp must be positive, sigma nonnegative and destripe quantile in (0, 1)")
    if not isinstance(config["destripe"], bool):
        raise ContractError("destripe must be explicitly boolean")
    Budget(**config.get("budget", {}))
    return config


def inspect_gex_grid(config):
    if version("bin2cell") != "0.3.5":
        raise ContractError("GEX grid preparation requires pinned bin2cell==0.3.5")
    source, output = Path(config["source"]), Path(config["output"])
    if not source.is_file():
        raise ContractError("Visium HD source H5AD is missing")
    if output.exists() or not output.parent.is_dir():
        raise ContractError("GEX image output must be new with an existing parent")
    storage = matrix_storage(source)
    backed = ad.read_h5ad(source, backed="r")
    try:
        if not {"array_row", "array_col"} <= set(backed.obs):
            raise ContractError("native Visium HD array_row/array_col coordinates are required")
        coords = backed.obs[["array_row", "array_col"]].to_numpy(dtype=float)
    finally:
        backed.file.close()
    if (coords.shape != (storage["shape"][0], 2) or not np.isfinite(coords).all()
            or not np.equal(coords, np.floor(coords)).all() or np.any(coords < 0)):
        raise ContractError("array coordinates must be unique nonnegative integer row/column pairs")
    if len(np.unique(coords, axis=0)) != len(coords):
        raise ContractError("duplicate array coordinates are not supported")
    base_h, base_w = int(coords[:, 0].max()) + 1, int(coords[:, 1].max()) + 1
    height, width = np.round(np.array([base_h, base_w]) * 2 / config["mpp"]).astype(int)
    image_bytes = int(height) * int(width)
    estimated = storage["working_bytes"] + len(coords) * 2048 + image_bytes * 12 + 1024**3
    budget = Budget(**config.get("budget", {}))
    return dict(preflight(estimated, budget, output.parent), bins=storage["shape"][0],
        features=storage["shape"][1], array_shape=[base_h, base_w], image_shape=[int(height), int(width)],
        image_bytes=image_bytes, native_version="0.3.5", expression_value=config["value_key"],
        destripe_without_count_matrix_rescaling=config["destripe"])


def execute_gex_grid(config):
    import bin2cell as b2c

    inspection = inspect_gex_grid(config)
    output = Path(config["output"])
    output.mkdir()
    write_json(output / "run_config.json", dict(config, code_version=code_identity()))
    write_json(output / "preflight.json", inspection)
    start = time.monotonic()
    try:
        data = ad.read_h5ad(config["source"])
        if data.uns.get("spatialmapkit_input", {}).get("platform", "visium_hd") != "visium_hd":
            raise ContractError("GEX array-grid route requires Visium HD bin input")
        if config["destripe"] and config["value_key"] == config["counts_key"]:
            raise ContractError("destriped image value_key must differ from the raw counts_key")
        data.obs[config["counts_key"]] = np.asarray(data.X.sum(axis=1)).ravel()
        if config["destripe"]:
            b2c.destripe(data, counts_key=config["counts_key"],
                adjusted_counts_key=config["value_key"], quantile=config["destripe_quantile"],
                adjust_counts=False)
        elif config["value_key"] != config["counts_key"]:
            data.obs[config["value_key"]] = data.obs[config["counts_key"]].to_numpy(copy=True)
        values = data.obs[config["value_key"]].to_numpy(dtype=np.float64)
        if not np.isfinite(values).all():
            raise ContractError("GEX display values contain non-finite values after optional destriping")
        if values.min() == values.max():
            raise ContractError("GEX display values are constant; refusing to write a blank grid image")
        image_path = output / "gex_grid.tiff"
        b2c.check_array_coordinates(data)
        b2c.grid_image(data, config["value_key"], mpp=config["mpp"], sigma=config["sigma"],
                       save_path=str(image_path))
        with Image.open(image_path) as image:
            image_shape = [image.height, image.width]
        report = {"status": "completed", "operation": "bin2cell_gex_grid_preparation",
            "native_version": "0.3.5", "elapsed_seconds": time.monotonic() - start,
            "dataset_id": config["dataset_id"], "image": str(image_path), "image_shape": image_shape,
            "coordinate_basis": "array", "mpp": config["mpp"], "sigma_pixels": config["sigma"],
            "value_key": config["value_key"], "destripe": config["destripe"],
            "destripe_quantile": config["destripe_quantile"] if config["destripe"] else None,
            "raw_count_matrix_modified": False,
            "claim": "native Bin2cell GEX grid only; fluorescence segmentation and biological cell-boundary quality are separate"}
        write_json(output / "result.json", report)
        write_json(output / "gex_grid_manifest.json", report)
        return report
    except Exception as exc:
        write_json(output / "failure.json", {"status": "failed", "error_type": type(exc).__name__, "message": str(exc)})
        raise
