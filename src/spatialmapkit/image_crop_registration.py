"""Locate an unscaled image crop; report evidence without asserting registration."""
import json
from pathlib import Path

import numpy as np
from PIL import Image
import tifffile

from .errors import ContractError, ResourceLimit
from .resources import Budget, preflight
from .workflow import code_identity, write_json


def load_registration_config(config_path):
    path = Path(config_path).resolve()
    config = json.loads(path.read_text(encoding="utf-8"))
    required = {"schema_version", "source_image", "template_image", "output", "downsample"}
    if not isinstance(config, dict) or not required <= set(config) or set(config) - (required | {"memory_mib", "budget"}):
        raise ContractError("registration config has missing or unknown fields")
    if config["schema_version"] != 1 or type(config["downsample"]) is not int or config["downsample"] < 1:
        raise ContractError("registration requires schema 1 and a positive integer downsample")
    for key in ("source_image", "template_image", "output"):
        if not isinstance(config[key], str) or not config[key].strip():
            raise ContractError(f"{key} must be a nonempty path")
        config[key] = str((path.parent / config[key]).resolve())
    config.setdefault("memory_mib", 12288)
    if type(config["memory_mib"]) is not int or config["memory_mib"] <= 0:
        raise ContractError("memory_mib must be a positive integer")
    config.setdefault("budget", {"memory_gib": config["memory_mib"] / 1024, "disk_gib": 1,
                                  "threads": 1, "timeout_seconds": 1200, "max_output_gib": 1})
    if Budget(**config["budget"]).threads != 1:
        raise ContractError("registration requires one thread")
    return config


def inspect_registration(config):
    source, template, output = map(Path, (config["source_image"], config["template_image"], config["output"]))
    if not source.is_file() or not template.is_file() or output.exists() or not output.parent.is_dir():
        raise ContractError("registration inputs must exist and output must be new with an existing parent")
    with tifffile.TiffFile(source) as tif:
        series = tif.series[0]
        if len(tif.series) != 1 or series.axes != "YXS" or len(series.shape) != 3 or series.shape[2] != 3 or series.dtype != np.uint8:
            raise ContractError("source must be a single RGB uint8 TIFF series")
        height, width, _ = series.shape
    with Image.open(template) as image:
        tw, th = image.size
    if tw > width or th > height or min(tw, th) < 2 * config["downsample"]:
        raise ContractError("template dimensions are incompatible with source or downsample")
    estimate = height * width * 3 * 2 + tw * th * 40 + 1024**3
    if estimate > config["memory_mib"] * 1024**2:
        raise ResourceLimit("registration estimate exceeds declared memory_mib")
    return dict(preflight(estimate, Budget(**config["budget"]), output.parent),
                source_shape_yx=[height, width], template_shape_yx=[th, tw], registration_verified=False)


def execute_registration(config):
    import cv2
    cv2.setNumThreads(1)
    inspection = inspect_registration(config)
    source = tifffile.imread(config["source_image"], maxworkers=1)
    with Image.open(config["template_image"]) as image:
        template = np.asarray(image.convert("RGB"))
    height, width = source.shape[:2]
    th, tw = template.shape[:2]
    factor = config["downsample"]
    sw, sh = width // factor, height // factor
    small_source = cv2.resize(source, (sw, sh), interpolation=cv2.INTER_AREA)
    small_template = cv2.resize(template, (max(2, round(tw * sw / width)), max(2, round(th * sh / height))), interpolation=cv2.INTER_AREA)
    scores = cv2.matchTemplate(cv2.cvtColor(small_source, cv2.COLOR_RGB2GRAY),
                               cv2.cvtColor(small_template, cv2.COLOR_RGB2GRAY), cv2.TM_CCOEFF_NORMED)
    _, coarse, _, (cx, cy) = cv2.minMaxLoc(scores)
    radius = 2 * factor
    guess_x, guess_y = round(cx * width / sw), round(cy * height / sh)
    x0, y0 = max(0, guess_x - radius), max(0, guess_y - radius)
    x1, y1 = min(width, guess_x + tw + radius), min(height, guess_y + th + radius)
    roi = source[y0:y1, x0:x1]
    refined = cv2.matchTemplate(cv2.cvtColor(roi, cv2.COLOR_RGB2GRAY),
                                cv2.cvtColor(template, cv2.COLOR_RGB2GRAY), cv2.TM_CCOEFF_NORMED)
    _, score, _, (dx, dy) = cv2.minMaxLoc(refined)
    x, y = x0 + dx, y0 + dy
    crop = source[y:y + th, x:x + tw]
    difference = np.abs(crop.astype(np.int16) - template.astype(np.int16))
    output = Path(config["output"])
    output.mkdir()
    Image.fromarray(crop).save(output / "candidate.png")
    result = {"operation": "image_crop_registration", "code_version": code_identity(),
              "bbox_xyxy_zero_based_half_open": [x, y, x + tw, y + th], "coarse_correlation": float(coarse),
              "refined_correlation": float(score), "mean_absolute_channel_difference": float(difference.mean()),
              "exact_pixel_fraction": float(np.all(crop == template, axis=2).mean()),
              "registration_verified": False, "requires_independent_review": True,
              "limitations": "Unscaled, unrotated search; correlation does not establish provenance or unique registration."}
    write_json(output / "run_config.json", dict(config, code_version=result["code_version"]))
    write_json(output / "preflight.json", inspection)
    write_json(output / "result.json", result)
    return result
