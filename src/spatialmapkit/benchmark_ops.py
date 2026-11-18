"""Bounded, detached benchmark campaign operations for the MCP/CLI job API."""
import json
from pathlib import Path

from .benchmark import evaluate_campaign, read_manifest, run_campaign, validate_split_run_inputs
from .errors import ContractError, ResourceLimit
from .resources import Budget, preflight
from .workflow import code_identity, inspect_run, load_config, write_json


def _load(path):
    path = Path(path).resolve(strict=True)
    try:
        config = json.loads(path.read_text(encoding="utf-8"))
    except Exception as exc:
        raise ContractError(f"invalid benchmark operation config: {exc}") from exc
    if (not isinstance(config, dict) or config.get("schema_version") != 1
            or set(config) != {"schema_version", "manifest", "output", "budget"}
            or not isinstance(config["manifest"], str) or not isinstance(config["output"], str)
            or not isinstance(config["budget"], dict)):
        raise ContractError("benchmark operation config requires schema_version, manifest, output and budget")
    config["manifest"] = str((path.parent / config["manifest"]).resolve())
    config["output"] = str((path.parent / config["output"]).resolve())
    try:
        config["budget"] = Budget(**config["budget"]).__dict__
    except (TypeError, ValueError) as exc:
        raise ContractError(f"invalid benchmark resource budget: {exc}") from exc
    return config


def load_benchmark_run_config(path):
    return _load(path)


def load_benchmark_evaluation_config(path):
    return _load(path)


def declared_benchmark_paths(kind, config):
    manifest = read_manifest(config["manifest"], "run" if kind == "benchmark_run" else "evaluate")
    paths = [config["manifest"], config["output"]]
    if kind == "benchmark_run":
        for case in manifest["cases"]:
            paths.append(case["config"])
            if "split_manifest" in case:
                paths.append(case["split_manifest"])
            method_config = load_config(case["config"])
            from .operations import declared_paths
            paths.extend(declared_paths("mapping", method_config))
    else:
        for case in manifest["cases"]:
            if "run_directory" in case:
                paths.append(case["run_directory"])
            if "mapping_file" in case:
                paths.append(case["mapping_file"])
            if "identity_truth" in case:
                paths.append(case["identity_truth"])
            if "label_truth" in case:
                paths.append(case["label_truth"])
            if "split_manifest" in case:
                paths.append(case["split_manifest"])
            for spec in case.get("modality_truth", {}).values():
                paths.append(spec["observed"])
                if "transfer_job_directory" in spec:
                    paths.append(spec["transfer_job_directory"])
    return paths


def inspect_benchmark_run(config):
    manifest = read_manifest(config["manifest"], "run")
    output = Path(config["output"])
    if output.exists() or not output.parent.is_dir():
        raise ContractError("benchmark output must be a new directory under an existing parent")
    estimates, required_timeout, required_threads = [], manifest.get("total_timeout_seconds", 3600) + 60, 1
    required_disk, required_output = 1.0, 0.0
    rows = []
    for case in manifest["cases"]:
        method_config = load_config(case["config"])
        if "split_binding" in case:
            validate_split_run_inputs(method_config, case["split_binding"])
        preflight_config = dict(method_config,
            output=str(output.parent / f".{output.name}.{case['case_id']}.preflight"))
        inspection = inspect_run(preflight_config)
        estimates.append(inspection["estimated_working_bytes"])
        required_timeout = max(required_timeout, method_config.get("budget", {}).get("timeout_seconds", 1800))
        required_threads = max(required_threads, method_config.get("budget", {}).get("threads", 1))
        case_budget = method_config.get("budget", {})
        required_disk = max(required_disk, case_budget.get("disk_gib", 1.0))
        required_output += case_budget.get("max_output_gib", 10.0)
        rows.append({"case_id": case["case_id"], "dataset_id": case["dataset_id"],
                     "estimated_working_bytes": inspection["estimated_working_bytes"],
                     "method_budget": method_config.get("budget", {})})
    budget = config["budget"]
    if budget["memory_gib"] < max(load_config(c["config"]).get("budget", {}).get("memory_gib", 8) for c in manifest["cases"]) + 0.5:
        raise ResourceLimit("campaign supervisor memory budget must exceed the largest case budget by at least 0.5 GiB")
    if budget["timeout_seconds"] < required_timeout:
        raise ResourceLimit("campaign supervisor timeout must cover the manifest and every case timeout")
    if budget["threads"] < required_threads:
        raise ResourceLimit("campaign supervisor thread budget must cover each case thread budget")
    if budget["disk_gib"] < required_disk:
        raise ResourceLimit("campaign supervisor disk reserve must cover each case disk reserve")
    if budget["max_output_gib"] < required_output + 0.1:
        raise ResourceLimit("campaign supervisor output limit must cover the sum of per-case output limits")
    campaign_estimate = max(estimates) + 256 * 1024**2
    resources = preflight(campaign_estimate, Budget(**budget), output.parent)
    return {"status": "passed", "operation": "benchmark_run", "cases": rows,
            "estimated_working_bytes": campaign_estimate, "sequential_cases": len(rows),
            "truth_read": False, **resources,
            "claim": "campaign preflight only; no method run or evaluator truth access"}


def inspect_benchmark_evaluation(config):
    manifest = read_manifest(config["manifest"], "evaluate")
    output = Path(config["output"])
    if output.exists() or not output.parent.is_dir():
        raise ContractError("benchmark evaluation output must be a new directory under an existing parent")
    estimates = []
    for case in manifest["cases"]:
        mapping_path = Path(case["mapping_file"]) if "mapping_file" in case else Path(case["run_directory"]) / "mapping.json"
        mapping_memory_mib = case.get("mapping_memory_mib", 512)
        if not isinstance(mapping_memory_mib, int) or isinstance(mapping_memory_mib, bool) or mapping_memory_mib < 1:
            raise ContractError("mapping_memory_mib must be a positive integer")
        estimated_mapping_bytes = mapping_path.stat().st_size * 8 + 64 * 1024**2
        if estimated_mapping_bytes > mapping_memory_mib * 1024**2:
            raise ResourceLimit("mapping JSON size exceeds its declared evaluation memory budget")
        estimates.append(estimated_mapping_bytes)
        for spec in case.get("modality_truth", {}).values():
            memory_mib = spec.get("memory_mib", 512)
            if not isinstance(memory_mib, int) or isinstance(memory_mib, bool) or memory_mib < 1:
                raise ContractError("modality evaluator memory_mib must be a positive integer")
            estimates.append(memory_mib * 1024**2)
        if "label_truth" in case:
            label_truth = Path(case["label_truth"])
            memory_mib = case.get("label_truth_memory_mib", 512)
            if not isinstance(memory_mib, int) or isinstance(memory_mib, bool) or memory_mib < 1:
                raise ContractError("label_truth_memory_mib must be a positive integer")
            estimated_truth_bytes = label_truth.stat().st_size * 8 + 64 * 1024**2
            if estimated_truth_bytes > memory_mib * 1024**2:
                raise ResourceLimit("label truth size exceeds its declared evaluation memory budget")
            estimates.append(estimated_truth_bytes)
    estimate = max(estimates, default=256 * 1024**2)
    budget = config["budget"]
    if budget["memory_gib"] * 1024**3 < estimate + 256 * 1024**2:
        raise ResourceLimit("evaluation supervisor memory budget must exceed the largest evaluator block budget by 256 MiB")
    resources = preflight(estimate + 256 * 1024**2, Budget(**budget), output.parent)
    return {"status": "passed", "operation": "benchmark_evaluation", "cases": len(manifest["cases"]),
            "estimated_working_bytes": estimate + 256 * 1024**2, "truth_read": "evaluator_only", **resources,
            "claim": "evaluation preflight only; evaluator truth remains inaccessible to method runs"}


def run_benchmark_operation(config, operation):
    output = Path(config["output"])
    if operation == "benchmark_run":
        summary = run_campaign(config["manifest"], output)
        compact = {"status": summary["status"], "total": summary["total"],
            "completed": summary["completed"], "elapsed_seconds": summary["elapsed_seconds"],
            "truth_read": False, "summary_path": str(output / "summary.json"),
            "cases": [{key: case.get(key) for key in ("case_id", "dataset_id", "method", "task",
                "run_directory", "status", "reason", "error_type", "resource_usage") if key in case}
                for case in summary["cases"]]}
        write_json(output / "result.json", compact)
        return compact
    output.mkdir(parents=True, exist_ok=False)
    report_path = output / "evaluation.json"
    report = evaluate_campaign(config["manifest"], report_path)
    write_json(output / "run_config.json", dict(config, code_version=code_identity()))
    compact = {"status": "evaluation_finished", "total": len(report["cases"]),
        "evaluated": sum(case.get("status") == "evaluated" for case in report["cases"]),
        "unscored": sum(case.get("status") != "evaluated" for case in report["cases"]),
        "truth_read": "evaluator_only", "evaluation_report": str(report_path),
        "cases": [{key: case.get(key) for key in ("case_id", "dataset_id", "status", "reason", "error_type")
                   if key in case} for case in report["cases"]]}
    write_json(output / "result.json", compact)
    return compact

