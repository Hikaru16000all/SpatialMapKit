"""Truth-free benchmark orchestration, with evaluation in a separate invocation."""
import json
from pathlib import Path
import re
import time

import numpy as np

from .errors import ContractError
from .evaluation import identity_metrics
from .matching import MappingResult
from .runner import run_bounded
from .workflow import code_identity, load_config, write_json


def frozen_group_split(units, *, group_kind, seed=0):
    """Assign complete biological/section groups to train/validation/test."""
    if group_kind not in {"donor", "animal", "section"}:
        raise ContractError("group_kind must explicitly be donor, animal or section")
    if not isinstance(seed, int) or isinstance(seed, bool) or not 0 <= seed < 2**32:
        raise ContractError("split seed must be a nonnegative 32-bit integer")
    if not isinstance(units, dict) or not units or any(not isinstance(k, str) or not k or not isinstance(v, str) or not v for k, v in units.items()):
        raise ContractError("units must map distinct sample IDs to known nonempty group IDs")
    groups = sorted(set(units.values()))
    if len(groups) < 3:
        raise ContractError("at least three independent groups required for three-way split")
    shuffled = np.random.default_rng(seed).permutation(groups).tolist()
    n_test = max(1, int(len(groups) * 0.2))
    n_validation = max(1, int(len(groups) * 0.2))
    group_assignment = {g: "test" if i < n_test else "validation" if i < n_test + n_validation else "train"
                        for i, g in enumerate(shuffled)}
    return {"schema_version": 1, "seed": seed, "group_kind": group_kind,
        "groups": group_assignment, "units": {k: group_assignment[v] for k, v in units.items()},
        "generalization_claim": f"{group_kind}-held-out only; other independence requires evidence"}


def read_manifest(path, kind):
    path = Path(path).resolve()
    manifest = json.loads(path.read_text(encoding="utf-8"))
    if not isinstance(manifest, dict) or manifest.get("schema_version") != 1:
        raise ContractError("benchmark schema_version must be 1")
    allowed = {"schema_version", "cases", "total_timeout_seconds"} if kind == "run" else {"schema_version", "cases"}
    if set(manifest) - allowed:
        raise ContractError("unknown benchmark manifest fields; evaluator truth belongs in a separate manifest")
    cases = manifest.get("cases")
    if not isinstance(cases, list) or not cases:
        raise ContractError("nonempty benchmark cases required")
    seen = set()
    required_case = {"case_id", "dataset_id", "config"} if kind == "run" else {"case_id", "dataset_id", "run_directory"}
    allowed_case = required_case if kind == "run" else required_case | {"identity_truth", "modality_truth"}
    for case in cases:
        if not isinstance(case, dict) or not required_case <= set(case) or set(case) - allowed_case:
            raise ContractError("case fields must exactly match the run or evaluator schema")
        if kind != "run" and not ({"identity_truth", "modality_truth"} & set(case)):
            raise ContractError("evaluator requires identity_truth and/or modality_truth")
        identifier = case["case_id"]
        if not isinstance(identifier, str) or not re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9_-]{0,79}", identifier):
            raise ContractError("case_id must be a safe unique identifier")
        if identifier in seen or not isinstance(case["dataset_id"], str) or not case["dataset_id"]:
            raise ContractError("duplicate case_id or missing dataset_id")
        seen.add(identifier)
        for field in ({"config"} if kind == "run" else {"run_directory", "identity_truth"} & set(case)):
            if not isinstance(case[field], str) or not case[field]:
                raise ContractError("case paths must be nonempty strings")
            case[field] = str((path.parent / case[field]).resolve())
        if "modality_truth" in case:
            modalities = case["modality_truth"]
            if not isinstance(modalities, dict) or not modalities or set(modalities) - {"rna", "atac", "protein"}:
                raise ContractError("modality_truth must contain rna/atac/protein evaluator specifications")
            for spec in modalities.values():
                if (not isinstance(spec, dict) or not {"observed", "evidence"} <= set(spec)
                        or set(spec) - {"observed", "evidence", "memory_mib", "block_features"}
                        or not isinstance(spec["observed"], str) or not spec["observed"]
                        or spec["evidence"] not in {"paired_measured_modality", "heldout_features", "generated_auxiliary"}):
                    raise ContractError("invalid evaluator modality specification")
                spec["observed"] = str((path.parent / spec["observed"]).resolve())
    if kind == "run":
        timeout = manifest.get("total_timeout_seconds", 3600)
        if not isinstance(timeout, int) or isinstance(timeout, bool) or timeout <= 0:
            raise ContractError("total_timeout_seconds must be a positive integer")
        manifest["total_timeout_seconds"] = timeout
    return manifest


def run_campaign(manifest_path, output_directory):
    manifest = read_manifest(manifest_path, "run")
    root = Path(output_directory).resolve()
    if root.exists():
        raise ContractError("campaign output already exists")
    # Validate all configs before creating a campaign; never open evaluator truth.
    configs = {case["case_id"]: load_config(case["config"]) for case in manifest["cases"]}
    root.mkdir(parents=True)
    write_json(root / "manifest.json", dict(manifest, code_version=code_identity(), truth_read=False))
    start = time.monotonic()
    outcomes = []
    for case in manifest["cases"]:
        identifier = case["case_id"]
        config = dict(configs[identifier], output=str(root / identifier))
        remaining = manifest["total_timeout_seconds"] - (time.monotonic() - start)
        timeout = config.get("budget", {}).get("timeout_seconds", 1800)
        record = {"case_id": identifier, "dataset_id": case["dataset_id"], "method": config["method"],
                  "task": config["task"], "run_directory": config["output"], "formal_result": False}
        if timeout > remaining:
            record.update(status="budget_blocked", reason="declared case timeout does not fit remaining campaign budget")
        else:
            snapshot = root / f"{identifier}.config.json"
            write_json(snapshot, config)
            try:
                result = run_bounded(snapshot, config)
                resource = json.loads((Path(config["output"]) / "resource_usage.json").read_text(encoding="utf-8"))
                record.update(status="completed", result=result, resource_usage=resource)
            except Exception as exc:
                record.update(status="failed", error_type=type(exc).__name__, reason=str(exc))
        outcomes.append(record)
        # Append-only progress remains readable even if a later case fails.
        with (root / "progress.jsonl").open("a", encoding="utf-8") as stream:
            stream.write(json.dumps(record, ensure_ascii=False, allow_nan=False) + "\n")
    report = {"status": "campaign_attempts_finished", "truth_read": False,
              "total": len(outcomes), "completed": sum(r["status"] == "completed" for r in outcomes),
              "elapsed_seconds": time.monotonic() - start, "cases": outcomes,
              "no_accuracy_or_ranking_generated": True}
    write_json(root / "summary.json", report)
    return report


def evaluate_campaign(manifest_path, output_path):
    manifest = read_manifest(manifest_path, "evaluate")
    if Path(output_path).exists():
        raise ContractError("evaluation output already exists")
    results = []
    for case in manifest["cases"]:
        record = {"case_id": case["case_id"], "dataset_id": case["dataset_id"]}
        directory = Path(case["run_directory"])
        try:
            usage = json.loads((directory / "resource_usage.json").read_text(encoding="utf-8"))
            completion = json.loads((directory / "result.json").read_text(encoding="utf-8"))
            if usage.get("worker_exit_code") != 0 or usage.get("termination_reason") or completion.get("status") != "completed":
                raise ContractError("run is not supervisor-verified complete")
            payload = json.loads((directory / "mapping.json").read_text(encoding="utf-8"))
            assignments = payload["assignments"]
            mapping = MappingResult(tuple(x["spatial_id"] for x in assignments), tuple(x["reference_id"] for x in assignments),
                tuple(x["score"] for x in assignments), payload["task"], payload["provenance"])
            errors = {}
            scored = False
            if "identity_truth" in case:
                try:
                    truth = json.loads(Path(case["identity_truth"]).read_text(encoding="utf-8"))
                    record["metric"] = identity_metrics(mapping, truth)
                    scored = True
                except Exception as exc:
                    errors["identity"] = {"reason": str(exc), "error_type": type(exc).__name__}
            if "modality_truth" in case:
                from .modality_evaluation import evaluate_modality
                modalities = {}
                for modality, spec in case["modality_truth"].items():
                    try:
                        prediction = directory / ("selected_reference_rna.h5ad" if modality == "rna" else f"transferred_{modality}.h5ad")
                        modalities[modality] = evaluate_modality(prediction, spec["observed"],
                            evidence=spec["evidence"], memory_mib=spec.get("memory_mib", 512),
                            block_features=spec.get("block_features", 64))
                        scored = True
                    except Exception as exc:
                        errors[modality] = {"reason": str(exc), "error_type": type(exc).__name__}
                record["modality_metrics"] = modalities
            record.update(status="evaluated" if scored else "unscored", evaluation_errors=errors, resource_usage=usage)
        except Exception as exc:
            record.update(status="unscored", reason=str(exc), error_type=type(exc).__name__)
        results.append(record)
    report = {"cases": results, "total": len(results), "scored": sum(r["status"] == "evaluated" for r in results),
              "undefined_or_failed_scores_filled": False, "composite_ranking": None,
              "claim": "separate per-case identity and declared modality evidence; no cross-dataset universal ranking"}
    write_json(output_path, report)
    return report
