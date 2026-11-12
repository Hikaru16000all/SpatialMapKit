"""Bounded 10x RNA+ATAC reference preparation operation."""
import json
from pathlib import Path

from .errors import ContractError, ResourceLimit
from .paired_10x import inspect_10x_multiome_source, prepare_10x_multiome_reference
from .resources import Budget, preflight


def load_multiome_reference_config(path):
    path = Path(path).resolve(strict=True)
    try:
        config = json.loads(path.read_text(encoding="utf-8"))
    except Exception as exc:
        raise ContractError(f"invalid multiome-reference configuration: {exc}") from exc
    allowed = {"schema_version", "source", "output", "budget"}
    if (not isinstance(config, dict) or set(config) != allowed
            or config.get("schema_version") != 1 or not isinstance(config["budget"], dict)):
        raise ContractError("multiome-reference config requires schema_version, source, output and budget")
    for key in ("source", "output"):
        if not isinstance(config[key], str) or not config[key].strip():
            raise ContractError(f"multiome-reference {key} must be a nonempty path")
        config[key] = str((path.parent / config[key]).resolve())
    try:
        config["budget"] = Budget(**config["budget"]).__dict__
    except (TypeError, ValueError) as exc:
        raise ContractError(f"invalid multiome-reference resource budget: {exc}") from exc
    return config


def inspect_multiome_reference(config):
    source, output = Path(config["source"]), Path(config["output"])
    if not source.is_file() or output.exists() or not output.parent.is_dir():
        raise ContractError("multiome source must exist and output must be new under an existing parent")
    metadata = inspect_10x_multiome_source(source)
    budget = Budget(**config["budget"])
    resources = preflight(metadata["estimated_working_bytes"], budget, output.parent)
    if metadata["estimated_output_bytes"] > budget.max_output_gib * 1024**3:
        raise ResourceLimit("multiome output estimate exceeds the declared maximum output size")
    if resources["free_disk_bytes"] < metadata["estimated_output_bytes"] + budget.disk_gib * 1024**3:
        raise ResourceLimit("free disk must cover projected multiome outputs plus the declared reserve")
    return {"status": "passed", "operation": "multiome_reference_prepare",
        **metadata, **resources, "truth_read": False,
        "claim": "paired reference import preflight only; no spatial truth or biological admission"}


def execute_multiome_reference(config):
    inspect_multiome_reference(config)
    budget = Budget(**config["budget"])
    return prepare_10x_multiome_reference(config["source"], config["output"],
        memory_gib=budget.memory_gib, disk_gib=budget.disk_gib,
        max_output_gib=budget.max_output_gib)
