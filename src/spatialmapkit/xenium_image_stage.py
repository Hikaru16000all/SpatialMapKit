"""Stage one explicitly named native Xenium morphology image from its ZIP."""
import json
from pathlib import Path
import shutil
import zipfile

from .errors import ContractError
from .resources import Budget, preflight
from .workflow import code_identity, write_json

ALLOWED_IMAGES = {"morphology_focus.ome.tif", "morphology_mip.ome.tif", "morphology.ome.tif"}


def load_image_stage_config(path):
    path = Path(path).resolve()
    config = json.loads(path.read_text(encoding="utf-8"))
    if not isinstance(config, dict) or set(config) != {"schema_version", "archive", "output", "image", "budget"} or config["schema_version"] != 1:
        raise ContractError("image stage requires schema 1, archive, output, image and budget")
    if config["image"] not in ALLOWED_IMAGES:
        raise ContractError("image must name one supported native morphology file")
    for key in ("archive", "output"):
        if not isinstance(config[key], str) or not config[key].strip():
            raise ContractError(f"{key} must be a nonempty path")
        config[key] = str((path.parent / config[key]).resolve())
    Budget(**config["budget"])
    return config


def inspect_image_stage(config):
    archive, output = Path(config["archive"]), Path(config["output"])
    if not archive.is_file() or output.exists() or not output.parent.is_dir():
        raise ContractError("archive must exist and output must be new under an existing parent")
    with zipfile.ZipFile(archive) as source:
        matches = [x for x in source.infolist() if x.filename == config["image"]]
        if len(matches) != 1 or matches[0].is_dir() or (matches[0].external_attr >> 16) & 0o170000 == 0o120000:
            raise ContractError("archive must contain exactly one regular requested image")
        size = matches[0].file_size
    budget = Budget(**config["budget"])
    if size > budget.max_output_gib * 1024**3:
        raise ContractError("image exceeds maximum output budget")
    result = preflight(128 * 1024**2, budget, output.parent)
    if result["free_disk_bytes"] < size + budget.disk_gib * 1024**3:
        raise ContractError("free disk does not cover image and reserve")
    return dict(result, operation="xenium_image_stage", image=config["image"], unpacked_bytes=size,
                claim="single source image only; no coordinate alignment or segmentation claim")


def execute_image_stage(config):
    inspection = inspect_image_stage(config)
    output = Path(config["output"])
    output.mkdir()
    with zipfile.ZipFile(config["archive"]) as archive:
        with archive.open(config["image"]) as source, (output / config["image"]).open("xb") as target:
            shutil.copyfileobj(source, target, length=1024**2)
    result = {"operation": "xenium_image_stage", "code_version": code_identity(), "image": config["image"],
              "source_archive": config["archive"], "unpacked_bytes": inspection["unpacked_bytes"],
              "image_registration_verified": False}
    write_json(output / "preflight.json", inspection)
    write_json(output / "run_config.json", dict(config, code_version=result["code_version"]))
    write_json(output / "result.json", result)
    return result
