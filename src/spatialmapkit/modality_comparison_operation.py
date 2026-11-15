"""Bounded comparison of existing independent evaluation reports."""
import json
from pathlib import Path
from .errors import ContractError
from .resources import Budget, preflight
from .workflow import write_json


def load_comparison_config(path):
    path = Path(path).resolve()
    config = json.loads(path.read_text(encoding="utf-8"))
    if not isinstance(config, dict) or set(config) != {"schema_version", "reports", "output", "budget"} or config["schema_version"] != 1:
        raise ContractError("comparison config requires schema 1, reports, output and budget")
    if not isinstance(config["reports"], dict) or len(config["reports"]) < 2:
        raise ContractError("at least two named reports are required")
    for key, value in config["reports"].items():
        if not isinstance(key, str) or not key.strip() or not isinstance(value, str) or not value.strip():
            raise ContractError("report names and paths must be nonempty")
        config["reports"][key] = str((path.parent / value).resolve())
    if not isinstance(config["output"], str) or not config["output"].strip():
        raise ContractError("output must be a nonempty path")
    config["output"] = str((path.parent / config["output"]).resolve())
    Budget(**config["budget"])
    return config


def inspect_comparison(config):
    output = Path(config["output"])
    paths = [Path(x) for x in config["reports"].values()]
    if any(not p.is_file() for p in paths) or output.exists() or not output.parent.is_dir():
        raise ContractError("reports must exist and output must be new under an existing parent")
    estimate = sum(x.stat().st_size for x in paths) * 16 + 128 * 1024**2
    return dict(preflight(estimate, Budget(**config["budget"]), output.parent), operation="modality_comparison")


def execute_comparison(config):
    from .modality_comparison import compare_modality_reports
    inspection = inspect_comparison(config)
    output = Path(config["output"])
    output.mkdir()
    result = compare_modality_reports(config["reports"], output / "result.json")
    write_json(output / "preflight.json", inspection)
    write_json(output / "run_config.json", config)
    return result
