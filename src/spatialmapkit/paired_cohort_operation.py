"""Config and resource inspection for multi-library paired count cohorts."""

import json
from pathlib import Path

from .errors import ContractError
from .paired_cohort import inspect_cohort
from .resources import Budget
from .workflow import write_json


def load_cohort_config(path):
    from .paired_cohort import load_cohort_config as load
    return load(path)


def inspect_cohort_config(config):
    return inspect_cohort(config)


def execute_cohort(config):
    from .paired_cohort import prepare_paired_cohort
    inspection = inspect_cohort(config)
    result = prepare_paired_cohort(config)
    output = Path(config["output"])
    write_json(output / "result.json", result)
    write_json(output / "preflight.json", inspection)
    write_json(output / "run_config.json", dict(config, code_version=result["code_version"]))
    return result


def load_cohort_audit_config(path):
    path = Path(path).resolve()
    raw = json.loads(path.read_text(encoding="utf-8"))
    expected = {"schema_version", "samples", "rna_feature_ids", "protein_feature_ids",
                "reference", "output", "budget"}
    allowed = (expected, expected | {"protein_feature_sources"},
               expected | {"audit_report"},
               expected | {"protein_feature_sources", "audit_report"})
    if not isinstance(raw, dict) or set(raw) not in allowed:
        raise ContractError("paired cohort audit config requires schema 1, sources, reference, output and budget")
    if raw.get("schema_version") != 1 or not isinstance(raw["samples"], list) or not raw["samples"]:
        raise ContractError("paired cohort audit config requires schema 1 and source samples")
    sample_ids = []
    for sample in raw["samples"]:
        if not isinstance(sample, dict) or set(sample) != {"sample_id", "source"}:
            raise ContractError("each audit sample requires sample_id and source")
        sample["source"] = str((path.parent / sample["source"]).resolve())
        if not isinstance(sample["sample_id"], str) or not sample["sample_id"]:
            raise ContractError("audit sample_id must be nonempty")
        sample_ids.append(sample["sample_id"])
    if len(set(sample_ids)) != len(sample_ids):
        raise ContractError("audit sample IDs must be unique")
    for key in ("rna_feature_ids", "protein_feature_ids"):
        values = raw[key]
        if (not isinstance(values, list) or not values
                or any(not isinstance(value, str) or not value for value in values)
                or len(values) != len(set(values))):
            raise ContractError(f"{key} must be a nonempty ordered unique ID list")
    if "protein_feature_sources" in raw:
        links = raw["protein_feature_sources"]
        if not isinstance(links, dict) or set(links) != set(sample_ids):
            raise ContractError("protein feature source maps must match the audit sample list")
        for sample_id in sample_ids:
            mapping = links[sample_id]
            if (not isinstance(mapping, dict) or set(mapping) != set(raw["protein_feature_ids"])
                    or any(not isinstance(value, str) or not value for value in mapping.values())
                    or len(set(mapping.values())) != len(mapping)):
                raise ContractError(f"protein feature source map is invalid for {sample_id}")
    for key in ("reference", "output"):
        if not isinstance(raw[key], str) or not raw[key]:
            raise ContractError(f"{key} must be a nonempty path")
        raw[key] = str((path.parent / raw[key]).resolve())
    Budget(**raw["budget"])
    raw["audit_report"] = str(Path(raw.get("audit_report", str(Path(raw["output"]) / "result.json"))).resolve())
    return raw


def inspect_cohort_audit(config):
    reference, output = Path(config["reference"]), Path(config["output"])
    if not reference.is_dir() or output.exists() or not output.parent.is_dir():
        raise ContractError("audit reference must exist and audit output must be new")
    if Path(config["reference"]) == output:
        raise ContractError("audit output must be separate from its source reference")
    for assay in ("rna", "protein"):
        if not (reference / f"reference_{assay}.h5ad").is_file():
            raise ContractError(f"cohort reference lacks {assay} H5AD")
    from .paired_cohort import inspect_cohort
    cohort_config = dict(config, output=str(output.parent / (output.name + ".preflight")))
    inspection = inspect_cohort(cohort_config)
    inspection["operation"] = "paired_cohort_audit"
    inspection["reference"] = str(reference)
    inspection["audit_report"] = str(output / "result.json")
    return inspection


def execute_cohort_audit(config):
    from .paired_cohort import audit_paired_cohort
    inspection = inspect_cohort_audit(config)
    output = Path(config["output"])
    output.mkdir()
    result = audit_paired_cohort(config)
    write_json(output / "result.json", result)
    write_json(output / "preflight.json", inspection)
    write_json(output / "run_config.json", dict(config, code_version=result["code_version"]))
    return result
