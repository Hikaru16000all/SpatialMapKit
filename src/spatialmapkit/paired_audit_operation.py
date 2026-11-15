"""Run paired source-value audit with the standard RSS supervisor."""
import json
from pathlib import Path

from .errors import ContractError
from .paired_reference import inspect_paired_reference
from .resources import Budget
from .workflow import write_json


def load_paired_audit_config(path):
    path = Path(path).resolve()
    config = json.loads(path.read_text(encoding="utf-8"))
    if not isinstance(config, dict) or set(config) != {"schema_version", "source", "reference", "output", "budget"} or config["schema_version"] != 1:
        raise ContractError("paired audit config requires source, reference, output and budget")
    for key in ("source", "reference", "output"):
        if not isinstance(config[key], str) or not config[key].strip():
            raise ContractError(f"{key} must be a nonempty path")
        config[key] = str((path.parent / config[key]).resolve())
    Budget(**config["budget"])
    return config


def inspect_paired_audit(config):
    source, reference, output = map(Path, (config["source"], config["reference"], config["output"]))
    if not source.is_dir() or not reference.is_dir() or output.exists() or not output.parent.is_dir():
        raise ContractError("source and reference directories must exist and output must be new")
    if any(not (reference / f"reference_{name}.h5ad").is_file() for name in ("rna", "protein")):
        raise ContractError("paired reference RNA and protein files are required")
    inspection = inspect_paired_reference({"source": str(source), "output": str(output), "budget": config["budget"]})
    inspection["operation"] = "paired_reference_audit"
    return inspection


def execute_paired_audit(config):
    from .paired_reference_audit import audit_paired_reference
    inspection = inspect_paired_audit(config)
    output = Path(config["output"])
    output.mkdir()
    result = audit_paired_reference(config["source"], config["reference"], output / "result.json",
                                    memory_mib=int(Budget(**config["budget"]).memory_gib * 1024))
    write_json(output / "preflight.json", inspection)
    write_json(output / "run_config.json", dict(config, code_version=result["code_version"]))
    return result
