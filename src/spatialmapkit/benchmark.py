"""Truth-free benchmark orchestration, with evaluation in a separate invocation."""
import json
from pathlib import Path
import re
import time

import numpy as np

from .errors import ContractError, ResourceLimit
from .evaluation import identity_metrics, label_transfer_metrics
from .matching import MappingResult
from .runner import run_bounded
from .workflow import code_identity, inspect_run, load_config, write_json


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
    return {"schema_version": 2, "seed": seed, "group_kind": group_kind,
        "groups": group_assignment, "group_by_unit": dict(units),
        "units": {k: group_assignment[v] for k, v in units.items()},
        "generalization_claim": f"{group_kind}-held-out only; other independence requires evidence"}


def prepare_split_dataset(source_path, split_path, output_path, *, unit_column, partition,
                          memory_mib=4096, unit_id=None, include_obs_columns=()):
    """Materialize one frozen partition from an H5AD without mixing biological units."""
    from .data import matrix_storage
    from .matching import checked_ids
    import anndata as ad

    source = Path(source_path).resolve()
    split_file = Path(split_path).resolve()
    output = Path(output_path).resolve()
    if not source.is_file() or not split_file.is_file() or output.exists() or not output.parent.is_dir():
        raise ContractError("source/split must exist and output must be new under an existing directory")
    if source == output or not isinstance(unit_column, str) or not unit_column:
        raise ContractError("source/output must differ and unit_column must be nonempty")
    if partition not in {"train", "validation", "test"}:
        raise ContractError("partition must be train, validation or test")
    if not isinstance(memory_mib, int) or isinstance(memory_mib, bool) or memory_mib <= 0:
        raise ContractError("memory_mib must be a positive integer")
    if (not isinstance(include_obs_columns, (list, tuple))
            or any(not isinstance(name, str) or not name for name in include_obs_columns)
            or len(set(include_obs_columns)) != len(include_obs_columns)):
        raise ContractError("include_obs_columns must be a unique list of nonempty obs column names")
    try:
        split = json.loads(split_file.read_text(encoding="utf-8"))
        if (not isinstance(split, dict) or split.get("schema_version") != 2
                or split.get("group_kind") not in {"donor", "animal", "section"}
                or not isinstance(split.get("groups"), dict)
                or not isinstance(split.get("group_by_unit"), dict)
                or not isinstance(split.get("units"), dict)):
            raise ValueError("expected frozen group split schema version 2")
        seed = split.get("seed")
        if not isinstance(seed, int) or isinstance(seed, bool) or not 0 <= seed < 2**32:
            raise ValueError("invalid frozen split seed")
        if (len(split["groups"]) < 3 or any(not isinstance(group, str) or not group
                or assigned not in {"train", "validation", "test"}
                for group, assigned in split["groups"].items())):
            raise ValueError("invalid frozen group assignments")
        units = split["units"]
        for unit, group in split["group_by_unit"].items():
            assigned = units.get(unit)
            if (not isinstance(unit, str) or not unit or not isinstance(group, str) or not group
                    or assigned not in {"train", "validation", "test"}
                    or split["groups"].get(group) != assigned):
                raise ValueError(f"invalid frozen assignment for unit {unit!r}")
        if set(units) != set(split["group_by_unit"]):
            raise ValueError("unit and group axes differ")
        if set(units.values()) != {"train", "validation", "test"}:
            raise ValueError("frozen split must contain all three partitions")
    except Exception as exc:
        raise ContractError(f"invalid frozen split: {exc}") from exc
    selected_units = sorted(unit for unit, assigned in units.items() if assigned == partition)
    if unit_id is not None:
        if not isinstance(unit_id, str) or unit_id not in units:
            raise ContractError("unit_id must exist in frozen split")
        if units[unit_id] != partition:
            raise ContractError(f"unit {unit_id} belongs to {units[unit_id]}, not {partition}")
        selected_units = [unit_id]
    if not selected_units:
        raise ContractError(f"frozen split contains no units for {partition}")
    estimate = matrix_storage(source)["working_bytes"]
    if estimate > memory_mib * 1024**2:
        raise ResourceLimit("source H5AD exceeds declared split-preparation memory estimate")
    data = ad.read_h5ad(source, backed="r")
    try:
        checked_ids(data.obs_names.tolist(), "source observation IDs")
        checked_ids(data.var_names.tolist(), "source feature IDs")
        if unit_column not in data.obs:
            raise ContractError(f"source H5AD lacks unit column {unit_column}")
        missing_metadata = set(include_obs_columns) - set(data.obs.columns)
        if missing_metadata:
            raise ContractError(f"requested obs metadata columns are missing: {sorted(missing_metadata)}")
        source_units = data.obs[unit_column].tolist()
        if any(not isinstance(value, str) or not value for value in source_units):
            raise ContractError("source unit column must contain nonempty string IDs")
        unknown = sorted(set(source_units) - set(units))
        if unknown:
            raise ContractError(f"source contains {len(unknown)} units absent from frozen split")
        selected_unit_set = set(selected_units)
        keep = [index for index, unit in enumerate(source_units) if unit in selected_unit_set]
        if not keep:
            raise ContractError(f"source H5AD contains no observations assigned to {partition}")
        materialized_units = sorted({source_units[index] for index in keep})
        selected_view = data[keep, :]
        retained_obs_columns = list(dict.fromkeys([unit_column, *include_obs_columns]))
        retained_obsm = {}
        if "spatial" in data.obsm:
            retained_obsm["spatial"] = data.obsm["spatial"][keep].copy()
        selected = ad.AnnData(X=selected_view.X, obs=selected_view.obs[retained_obs_columns].copy(),
            var=data.var.copy(), obsm=retained_obsm)
        selected.uns["spatialmapkit_frozen_split"] = {
            "schema_version": 1, "split_manifest": str(split_file), "split_seed": split.get("seed"),
            "group_kind": split["group_kind"], "partition": partition, "unit_column": unit_column,
            "selected_units": materialized_units, "source_observations": int(data.n_obs),
            "selected_group_by_unit": {unit: split["group_by_unit"][unit] for unit in materialized_units},
            "selected_observations": int(selected.n_obs), "source_features": int(data.n_vars),
            "retained_obs_columns": retained_obs_columns,
            "excluded_obs_columns": [name for name in data.obs.columns if name not in retained_obs_columns],
            "retained_obsm": sorted(retained_obsm), "excluded_uns_layers_obsp_varm_varp": True,
            "train_only_fit_boundary": "fit on train partition artifact only; validation/test artifacts are held out"}
        selected.write_h5ad(output)
        return {"status": "prepared", "source": str(source), "split_manifest": str(split_file),
            "output": str(output), "partition": partition, "group_kind": split["group_kind"],
            "selected_units": materialized_units, "selected_observations": int(selected.n_obs),
            "requested_units": selected_units,
            "source_observations": int(data.n_obs), "features": int(data.n_vars),
            "retained_obs_columns": retained_obs_columns, "excluded_source_metadata": True,
            "estimated_working_bytes": estimate, "memory_mib": memory_mib,
            "claim": "only explicitly assigned frozen split units materialized; train-only fitting remains caller responsibility"}
    finally:
        data.file.close()


def read_manifest(path, kind):
    path = Path(path).resolve()
    manifest = json.loads(path.read_text(encoding="utf-8"))
    if not isinstance(manifest, dict) or manifest.get("schema_version") != 1:
        raise ContractError("benchmark schema_version must be 1")
    allowed = {"schema_version", "cases", "total_timeout_seconds", "partition"} if kind == "run" else {"schema_version", "cases", "partition"}
    if set(manifest) - allowed:
        raise ContractError("unknown benchmark manifest fields; evaluator truth belongs in a separate manifest")
    cases = manifest.get("cases")
    if not isinstance(cases, list) or not cases:
        raise ContractError("nonempty benchmark cases required")
    seen = set()
    required_case = {"case_id", "dataset_id", "config"} if kind == "run" else {"case_id", "dataset_id"}
    split_fields = {"split_manifest", "unit_id"}
    allowed_case = required_case | split_fields if kind == "run" else required_case | {"run_directory", "mapping_file", "mapping_memory_mib", "identity_truth", "modality_truth", "label_truth", "label_truth_memory_mib"} | split_fields
    for case in cases:
        if not isinstance(case, dict) or not required_case <= set(case) or set(case) - allowed_case:
            raise ContractError("case fields must exactly match the run or evaluator schema")
        if kind != "run" and (("run_directory" in case) == ("mapping_file" in case)):
            raise ContractError("evaluator case requires exactly one of run_directory or mapping_file")
        if "mapping_file" in case and ("modality_truth" in case or "split_manifest" in case):
            raise ContractError("mapping_file cases support identity/label truth only; modality and split evaluation require run_directory")
        if "mapping_memory_mib" in case and (not isinstance(case["mapping_memory_mib"], int)
                or isinstance(case["mapping_memory_mib"], bool) or case["mapping_memory_mib"] < 1):
            raise ContractError("mapping_memory_mib must be a positive integer")
        if kind != "run" and not ({"identity_truth", "modality_truth", "label_truth"} & set(case)):
            raise ContractError("evaluator requires identity_truth, modality_truth and/or label_truth")
        if "label_truth_memory_mib" in case and (
                "label_truth" not in case or not isinstance(case["label_truth_memory_mib"], int)
                or isinstance(case["label_truth_memory_mib"], bool) or case["label_truth_memory_mib"] < 1):
            raise ContractError("label_truth_memory_mib requires label_truth and must be a positive integer")
        identifier = case["case_id"]
        if not isinstance(identifier, str) or not re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9_-]{0,79}", identifier):
            raise ContractError("case_id must be a safe unique identifier")
        if identifier in seen or not isinstance(case["dataset_id"], str) or not case["dataset_id"]:
            raise ContractError("duplicate case_id or missing dataset_id")
        seen.add(identifier)
        if set(case) & split_fields and not split_fields <= set(case):
            raise ContractError("split_manifest and unit_id must be provided together")
        for field in ({"config"} if kind == "run" else {"run_directory", "mapping_file", "identity_truth", "label_truth"} & set(case)) | ({"split_manifest"} & set(case)):
            if not isinstance(case[field], str) or not case[field]:
                raise ContractError("case paths must be nonempty strings")
            case[field] = str((path.parent / case[field]).resolve())
        if "modality_truth" in case:
            modalities = case["modality_truth"]
            if not isinstance(modalities, dict) or not modalities or set(modalities) - {"rna", "atac", "protein"}:
                raise ContractError("modality_truth must contain rna/atac/protein evaluator specifications")
            for spec in modalities.values():
                if (not isinstance(spec, dict) or not {"observed", "evidence"} <= set(spec)
                        or set(spec) - {"observed", "evidence", "memory_mib", "block_features", "coverage_policy", "transfer_job_directory"}
                        or not isinstance(spec["observed"], str) or not spec["observed"]
                        or spec["evidence"] not in {"paired_measured_modality", "heldout_features", "generated_auxiliary"}
                        or not isinstance(spec.get("coverage_policy", "exact"), str)
                        or spec.get("coverage_policy", "exact") not in {"exact", "observed_subset"}):
                    raise ContractError("invalid evaluator modality specification")
                spec["observed"] = str((path.parent / spec["observed"]).resolve())
                if "transfer_job_directory" in spec:
                    if (not isinstance(spec["transfer_job_directory"], str)
                            or not spec["transfer_job_directory"].strip()):
                        raise ContractError("transfer_job_directory must be a nonempty path")
                    spec["transfer_job_directory"] = str(
                        (path.parent / spec["transfer_job_directory"]).resolve())
        if "label_truth" in case:
            if not isinstance(case["label_truth"], str) or not case["label_truth"]:
                raise ContractError("label_truth must be a nonempty evaluator-only path")
            case["label_truth"] = str((path.parent / case["label_truth"]).resolve())
        if "split_manifest" in case:
            split_path = Path(case["split_manifest"])
            try:
                split = json.loads(split_path.read_text(encoding="utf-8"))
                unit_id = case["unit_id"]
                if (not isinstance(unit_id, str) or not unit_id or split.get("schema_version") != 2
                        or split.get("group_kind") not in {"donor", "animal", "section"}
                        or not isinstance(split.get("groups"), dict) or not isinstance(split.get("units"), dict)
                        or unit_id not in split["units"] or unit_id not in split.get("group_by_unit", {})):
                    raise ValueError("invalid frozen split binding")
                group_id = split["group_by_unit"][unit_id]
                partition = split["units"][unit_id]
                if split["groups"].get(group_id) != partition or partition not in {"train", "validation", "test"}:
                    raise ValueError("inconsistent frozen split assignment")
            except Exception as exc:
                raise ContractError(f"invalid split binding for case {identifier}: {exc}") from exc
            case["split_binding"] = {"split_manifest": str(split_path), "unit_id": unit_id,
                "group_id": group_id, "group_kind": split["group_kind"], "partition": partition,
                "seed": split.get("seed")}
            selected_partition = manifest.get("partition")
            if selected_partition not in {"train", "validation", "test"}:
                raise ContractError("split-bound campaigns must select a train, validation or test partition")
            if partition != selected_partition:
                raise ContractError(f"case {identifier} is assigned to {partition}, not selected partition {selected_partition}")
        elif "partition" in manifest:
            raise ContractError("partition selection requires every case to bind a frozen split unit")
    if kind == "run":
        timeout = manifest.get("total_timeout_seconds", 3600)
        if not isinstance(timeout, int) or isinstance(timeout, bool) or timeout <= 0:
            raise ContractError("total_timeout_seconds must be a positive integer")
        manifest["total_timeout_seconds"] = timeout
    if "partition" in manifest and manifest["partition"] not in {"train", "validation", "test"}:
        raise ContractError("partition must be train, validation or test")
    return manifest


def validate_split_run_inputs(config, binding):
    """Require split-derived query/reference/modality files for a bound benchmark case."""
    import anndata as ad

    split_path = Path(binding["split_manifest"]).resolve()
    try:
        split = json.loads(split_path.read_text(encoding="utf-8"))
    except Exception as exc:
        raise ContractError(f"cannot read frozen split bound to campaign: {exc}") from exc

    def check_artifact(path, expected_partition, *, query_unit=None):
        source = ad.read_h5ad(path, backed="r")
        try:
            metadata = source.uns.get("spatialmapkit_frozen_split", {})
            if (metadata.get("schema_version") != 1
                    or Path(metadata.get("split_manifest", "")).resolve() != split_path
                    or metadata.get("split_seed") != split.get("seed")
                    or metadata.get("group_kind") != split.get("group_kind")
                    or metadata.get("partition") != expected_partition):
                raise ContractError(f"{path} lacks matching frozen {expected_partition} split provenance")
            units = metadata.get("selected_units")
            declared_groups = metadata.get("selected_group_by_unit")
            unit_column = metadata.get("unit_column")
            if isinstance(units, np.ndarray):
                units = units.tolist()
            if (not isinstance(units, (list, tuple)) or not units or not isinstance(declared_groups, dict)
                    or not isinstance(unit_column, str) or unit_column not in source.obs):
                raise ContractError(f"{path} has incomplete frozen split unit provenance")
            if len(set(units)) != len(units) or set(declared_groups) != set(units):
                raise ContractError(f"{path} frozen split unit metadata is inconsistent")
            actual_units = set(source.obs[unit_column].tolist())
            if actual_units != set(units):
                raise ContractError(f"{path} observations disagree with declared frozen split units")
            for unit in units:
                group = split.get("group_by_unit", {}).get(unit)
                if (group is None or declared_groups.get(unit) != group
                        or split.get("units", {}).get(unit) != expected_partition
                        or split.get("groups", {}).get(group) != expected_partition):
                    raise ContractError(f"{path} contains unit {unit} outside the expected frozen split")
            if query_unit is not None and set(units) != {query_unit}:
                raise ContractError(f"spatial query must contain only its bound unit {query_unit}")
        finally:
            source.file.close()

    check_artifact(config["spatial"], binding["partition"], query_unit=binding["unit_id"])
    check_artifact(config["reference"], "train")
    for modality, path in config.get("paired_modalities", {}).items():
        check_artifact(path, "train")


def validate_standalone_split_mapping(mapping, run_config, binding):
    """Verify a standalone run's frozen inputs and complete query assignment axis."""
    import anndata as ad

    validate_split_run_inputs(run_config, binding)
    spatial = ad.read_h5ad(run_config["spatial"], backed="r")
    try:
        spatial_ids = tuple(map(str, spatial.obs_names))
    finally:
        spatial.file.close()
    reference = ad.read_h5ad(run_config["reference"], backed="r")
    try:
        reference_ids = tuple(map(str, reference.obs_names))
    finally:
        reference.file.close()
    if len(set(spatial_ids)) != len(spatial_ids):
        raise ContractError("split-bound spatial input has duplicate observation IDs")
    if len(set(reference_ids)) != len(reference_ids):
        raise ContractError("split-bound reference input has duplicate observation IDs")
    if (len(mapping.spatial_ids) != len(mapping.reference_ids)
            or not set(mapping.reference_ids) <= set(reference_ids)):
        raise ContractError("standalone mapping selects references outside its frozen train axis")
    if mapping.task != run_config.get("task"):
        raise ContractError("standalone mapping task disagrees with its recorded run config")
    if mapping.task == "cell_unique":
        if (len(mapping.spatial_ids) != len(spatial_ids)
                or len(set(mapping.spatial_ids)) != len(mapping.spatial_ids)
                or set(mapping.spatial_ids) != set(spatial_ids)):
            raise ContractError("standalone cell mapping does not cover the complete frozen query axis")
        if len(set(mapping.reference_ids)) != len(mapping.reference_ids):
            raise ContractError("standalone cell mapping reuses a reference ID")
        return
    capacities = np.asarray(run_config.get("capacities"))
    if (capacities.shape != (len(spatial_ids),) or capacities.dtype.kind not in "iu"
            or (capacities < 0).any()):
        raise ContractError("standalone spot run config lacks valid ordered frozen capacities")
    expected = {spatial_ids[index]: int(capacity) for index, capacity in enumerate(capacities) if capacity > 0}
    observed = {}
    for spatial_id in mapping.spatial_ids:
        observed[spatial_id] = observed.get(spatial_id, 0) + 1
    if observed != expected:
        raise ContractError("standalone spot mapping does not fill the frozen query capacities")
    if len(set(mapping.reference_ids)) != len(mapping.reference_ids):
        raise ContractError("standalone spot mapping reuses a reference ID")


def run_campaign(manifest_path, output_directory):
    manifest = read_manifest(manifest_path, "run")
    root = Path(output_directory).resolve()
    if root.exists():
        raise ContractError("campaign output already exists")
    # Validate all configs before creating a campaign; never open evaluator truth.
    configs = {case["case_id"]: load_config(case["config"]) for case in manifest["cases"]}
    for case in manifest["cases"]:
        if "split_binding" in case:
            validate_split_run_inputs(configs[case["case_id"]], case["split_binding"])
    inspections = {}
    for case in manifest["cases"]:
        identifier = case["case_id"]
        try:
            # The per-case destination is newly created inside the campaign.
            # A method config's standalone output may already exist and must
            # not make an otherwise valid campaign appear infeasible.
            preflight_config = dict(configs[identifier],
                output=str(root.parent / f".{root.name}.{identifier}.preflight"))
            inspections[identifier] = {"status": "passed", **inspect_run(preflight_config)}
        except Exception as exc:
            inspections[identifier] = {"status": "failed", "error_type": type(exc).__name__,
                                       "reason": str(exc)}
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
                  "task": config["task"], "run_directory": config["output"], "formal_result": False,
                  "preflight": inspections[identifier]}
        if "split_binding" in case:
            record["split_binding"] = case["split_binding"]
        if inspections[identifier]["status"] != "passed":
            record.update(status="preflight_failed", error_type=inspections[identifier]["error_type"],
                          reason=inspections[identifier]["reason"])
        elif timeout > remaining:
            record.update(status="budget_blocked", reason="declared case timeout does not fit remaining campaign budget")
        else:
            snapshot = root / f"{identifier}.config.json"
            write_json(snapshot, config)
            try:
                result = run_bounded(snapshot, config, inspection=inspections[identifier])
                resource = json.loads((Path(config["output"]) / "resource_usage.json").read_text(encoding="utf-8"))
                record.update(status="completed", result=result, resource_usage=resource)
            except Exception as exc:
                record.update(status="failed", error_type=type(exc).__name__, reason=str(exc))
        outcomes.append(record)
        # Append-only progress remains readable even if a later case fails.
        with (root / "progress.jsonl").open("a", encoding="utf-8") as stream:
            stream.write(json.dumps(record, ensure_ascii=False, allow_nan=False) + "\n")
    resource_rows = []
    for record in outcomes:
        inspection = record.get("preflight", {})
        usage = record.get("resource_usage", {})
        case_config = configs[record["case_id"]]
        resource_rows.append({"case_id": record["case_id"], "dataset_id": record["dataset_id"],
            "method": record["method"], "task": record["task"], "status": record["status"],
            "budget": case_config.get("budget", {}),
            "estimated_working_bytes": inspection.get("estimated_working_bytes"),
            "available_memory_bytes_at_preflight": inspection.get("available_memory_bytes"),
            "free_disk_bytes_at_preflight": inspection.get("free_disk_bytes"),
            "sampled_peak_tree_rss_bytes": usage.get("sampled_peak_tree_rss_bytes"),
            "wall_seconds": usage.get("wall_seconds"), "output_bytes": usage.get("output_bytes"),
            "cpu_affinity_status": usage.get("cpu_affinity_status"),
            "termination_reason": usage.get("termination_reason"),
            "preflight_error": record.get("reason") if record["status"] == "preflight_failed" else None})
    report = {"status": "campaign_attempts_finished", "truth_read": False,
              "total": len(outcomes), "completed": sum(r["status"] == "completed" for r in outcomes),
              "elapsed_seconds": time.monotonic() - start, "cases": outcomes,
              "resource_summary": {"basis": "estimated preflight and sampled supervisor measurements are separate",
                                   "cases": resource_rows},
              "no_accuracy_or_ranking_generated": True}
    write_json(root / "summary.json", report)
    return report


def evaluate_campaign(manifest_path, output_path):
    manifest = read_manifest(manifest_path, "evaluate")
    if Path(output_path).exists():
        raise ContractError("evaluation output already exists")
    results = []
    identity_cases = []
    modality_cases = []
    label_cases = []
    for case in manifest["cases"]:
        record = {"case_id": case["case_id"], "dataset_id": case["dataset_id"]}
        directory = Path(case["run_directory"]) if "run_directory" in case else None
        standalone_split_config = None
        try:
            if "split_binding" in case and directory is not None:
                campaign_manifest_path = directory.parent / "manifest.json"
                if campaign_manifest_path.exists():
                    campaign_manifest = json.loads(campaign_manifest_path.read_text(encoding="utf-8"))
                    run_cases = {item["case_id"]: item for item in campaign_manifest.get("cases", [])}
                    run_case = run_cases.get(case["case_id"], {})
                    if run_case.get("split_binding") != case["split_binding"]:
                        raise ContractError("evaluator split binding does not match the method campaign")
                else:
                    run_config_path = directory / "run_config.json"
                    if not run_config_path.is_file():
                        raise ContractError("standalone split-bound run requires its recorded run_config.json")
                    standalone_split_config = json.loads(run_config_path.read_text(encoding="utf-8"))
                    if not isinstance(standalone_split_config, dict):
                        raise ContractError("standalone run_config.json must contain an object")
                    standalone_split_config.pop("code_version", None)
                record["split_binding"] = case["split_binding"]
                if standalone_split_config is not None:
                    record["split_validation_mode"] = "standalone_run_config_and_frozen_input_artifacts"
            if directory is not None:
                usage = json.loads((directory / "resource_usage.json").read_text(encoding="utf-8"))
                completion = json.loads((directory / "result.json").read_text(encoding="utf-8"))
                if usage.get("worker_exit_code") != 0 or usage.get("termination_reason") or completion.get("status") != "completed":
                    raise ContractError("run is not supervisor-verified complete")
                mapping_path = directory / "mapping.json"
            else:
                usage = {}
                mapping_path = Path(case["mapping_file"])
            mapping_memory_mib = case.get("mapping_memory_mib", 512)
            estimated_mapping_bytes = mapping_path.stat().st_size * 8 + 64 * 1024**2
            if estimated_mapping_bytes > mapping_memory_mib * 1024**2:
                raise ResourceLimit("mapping JSON exceeds its declared evaluation memory budget")
            payload = json.loads(mapping_path.read_text(encoding="utf-8"))
            assignments = payload["assignments"]
            mapping = MappingResult(tuple(x["spatial_id"] for x in assignments), tuple(x["reference_id"] for x in assignments),
                tuple(x["score"] for x in assignments), payload["task"], payload["provenance"])
            if standalone_split_config is not None:
                validate_standalone_split_mapping(mapping, standalone_split_config, case["split_binding"])
            provenance = payload.get("provenance", {}) or {}
            native_manifest = provenance.get("native_score_manifest", {}) or {}
            if not isinstance(native_manifest, dict):
                native_manifest = {}
            method_provenance = {key: value for key, value in {
                "project_route": provenance.get("method"),
                "native_method_id": native_manifest.get("method_id"),
                "source_version": native_manifest.get("source_version"),
                "adaptation": native_manifest.get("adaptation"),
                "decoder": provenance.get("decoder"),
                "adapted_unique_decoder": provenance.get("adapted_unique_decoder"),
            }.items() if value is not None}
            method_id = method_provenance.get("native_method_id", method_provenance.get("project_route"))
            record["method"] = method_id
            record["method_provenance"] = method_provenance
            errors = {}
            scored = False
            if "identity_truth" in case:
                try:
                    truth = json.loads(Path(case["identity_truth"]).read_text(encoding="utf-8"))
                    record["metric"] = identity_metrics(mapping, truth)
                    identity_cases.append({"case_id": case["case_id"], "dataset_id": case["dataset_id"],
                        "mapping": mapping, "truth": truth, "method": method_id,
                        "method_provenance": method_provenance})
                    scored = True
                except Exception as exc:
                    errors["identity"] = {"reason": str(exc), "error_type": type(exc).__name__}
            if "label_truth" in case:
                try:
                    truth_path = Path(case["label_truth"])
                    memory_mib = case.get("label_truth_memory_mib", 512)
                    estimated_truth_bytes = truth_path.stat().st_size * 8 + 64 * 1024**2
                    if estimated_truth_bytes > memory_mib * 1024**2:
                        raise ResourceLimit("label truth exceeds its declared evaluation memory budget")
                    truth = json.loads(truth_path.read_text(encoding="utf-8"))
                    record["label_metrics"] = label_transfer_metrics(mapping, truth)
                    label_cases.append({"case_id": case["case_id"], "dataset_id": case["dataset_id"],
                        "mapping": mapping, "truth": truth, "method": method_id,
                        "method_provenance": method_provenance})
                    scored = True
                except Exception as exc:
                    errors["labels"] = {"reason": str(exc), "error_type": type(exc).__name__}
            if "modality_truth" in case:
                from .modality_evaluation import evaluate_modality
                modalities = {}
                for modality, spec in case["modality_truth"].items():
                    try:
                        if directory is None:
                            raise ContractError("modality evaluation requires a supervisor-verified run_directory")
                        prediction = directory / f"transferred_{modality}.h5ad"
                        if "transfer_job_directory" in spec:
                            transfer_job = Path(spec["transfer_job_directory"])
                            outcome = json.loads((transfer_job / "outcome.json").read_text(encoding="utf-8"))
                            if outcome.get("state") != "completed":
                                raise ContractError("paired transfer job is not supervisor-verified complete")
                            transfer_operation_result = outcome.get("result", {})
                            transfer_prediction = Path(transfer_operation_result.get("prediction", "")).resolve()
                            transfer_run = transfer_prediction.parent
                            transfer_result = json.loads((transfer_run / "result.json").read_text(encoding="utf-8"))
                            transfer_config = json.loads((transfer_run / "run_config.json").read_text(encoding="utf-8"))
                            if (transfer_operation_result.get("status") != "completed"
                                    or transfer_operation_result.get("operation") != "paired_assignment_transfer"
                                    or transfer_operation_result != transfer_result
                                    or transfer_config.get("operation") != "paired_assignment_transfer"
                                    or Path(transfer_config.get("mapping", "")).resolve() != mapping_path.resolve()
                                    or transfer_result.get("all_values_and_axes_exact") is not True
                                    or transfer_result.get("evaluator_truth_read") is not False
                                    or transfer_prediction.parent != transfer_run.resolve()
                                    or transfer_prediction.name != f"transferred_{modality}.h5ad"):
                                raise ContractError("paired transfer job provenance does not match this mapping and modality")
                            prediction = transfer_prediction
                        modalities[modality] = evaluate_modality(prediction, spec["observed"],
                            evidence=spec["evidence"], memory_mib=spec.get("memory_mib", 512),
                            block_features=spec.get("block_features", 64),
                            coverage_policy=spec.get("coverage_policy", "exact"))
                        modality_cases.append({"case_id": case["case_id"],
                            "dataset_id": case["dataset_id"], "modality": modality,
                            "evidence": spec["evidence"], "observed": str(Path(spec["observed"]).resolve()),
                            "method": method_id, "method_provenance": method_provenance,
                            "metrics": modalities[modality]})
                        scored = True
                    except Exception as exc:
                        errors[modality] = {"reason": str(exc), "error_type": type(exc).__name__}
                record["modality_metrics"] = modalities
            record.update(status="evaluated" if scored else "unscored", evaluation_errors=errors, resource_usage=usage)
        except Exception as exc:
            record.update(status="unscored", reason=str(exc), error_type=type(exc).__name__)
        results.append(record)
    # Compare identity methods only on query IDs that every successfully scored
    # case predicted and every truth file annotated consistently.
    by_dataset = {}
    for item in identity_cases:
        by_dataset.setdefault(item["dataset_id"], []).append(item)
    common_domain = []
    for dataset_id, items in sorted(by_dataset.items()):
        if len(items) < 2:
            continue
        predicted = [set(item["mapping"].spatial_ids) for item in items]
        annotated = [set(item["truth"]) for item in items]
        candidate_ids = set.intersection(*predicted, *annotated)
        shared_ids = sorted(spatial_id for spatial_id in candidate_ids
            if len({item["truth"][spatial_id] for item in items}) == 1)
        per_case = []
        for item in items:
            assignments = dict(zip(item["mapping"].spatial_ids, item["mapping"].reference_ids))
            correct = sum(item["truth"][spatial_id] == assignments[spatial_id] for spatial_id in shared_ids)
            per_case.append({"case_id": item["case_id"], "method": item["method"],
                "method_provenance": item["method_provenance"],
                "common_domain_correct": correct, "common_domain_total": len(shared_ids),
                "common_domain_accuracy": correct / len(shared_ids) if shared_ids else None,
                "case_truth_annotated": len(item["truth"]),
                "common_domain_coverage_of_case_truth": len(shared_ids) / len(item["truth"]) if item["truth"] else None})
        common_domain.append({"dataset_id": dataset_id, "cases": per_case,
            "common_spatial_ids": shared_ids, "common_domain_total": len(shared_ids),
            "predicted_and_annotated_by_all_total": len(candidate_ids),
            "truth_disagreement_excluded": len(candidate_ids) - len(shared_ids),
            "claim": "direct identity accuracy on the intersection predicted by all successfully scored cases and consistently annotated by all their truth files; failed/unscored cases are excluded"})
    modality_groups = {}
    for item in modality_cases:
        key = (item["dataset_id"], item["modality"], item["evidence"], item["observed"])
        modality_groups.setdefault(key, []).append(item)
    common_modality = []
    for (dataset_id, modality, evidence, observed), items in sorted(modality_groups.items()):
        if len(items) < 2:
            continue
        common_spatial = sorted(set.intersection(*(set(item["metrics"].get("scored_spatial_ids",
            item["metrics"]["spatial_ids"])) for item in items)))
        common_features = sorted(set.intersection(*(set(item["metrics"]["feature_ids"]) for item in items)))
        feature_validity = []
        detection_ap_values = []
        detection_auroc_values = []
        for item in items:
            metrics = item["metrics"]
            by_feature = dict(zip(metrics["feature_ids"], metrics["pearson"]))
            feature_validity.append(by_feature)
            detection_ap_values.append(dict(zip(metrics["feature_ids"], metrics["average_precision"])))
            detection_auroc_values.append(dict(zip(metrics["feature_ids"], metrics["auroc"])))
        common_corr_features = [feature for feature in common_features
            if all(values.get(feature) is not None for values in feature_validity)]
        common_ap_features = [feature for feature in common_features
            if all(values.get(feature) is not None for values in detection_ap_values)]
        common_auroc_features = [feature for feature in common_features
            if all(values.get(feature) is not None for values in detection_auroc_values)]
        per_case = []
        for item, validity, ap_values, auroc_values in zip(items, feature_validity,
                detection_ap_values, detection_auroc_values):
            metrics = item["metrics"]
            mse_by_feature = dict(zip(metrics["feature_ids"], metrics["feature_mse"]))
            common_pearson = [validity[feature] for feature in common_corr_features]
            common_mse = [mse_by_feature[feature] for feature in common_features]
            common_ap = [ap_values[feature] for feature in common_ap_features]
            common_auroc = [auroc_values[feature] for feature in common_auroc_features]
            per_case.append({"case_id": item["case_id"],
                "method": item["method"],
                "method_provenance": item["method_provenance"],
                "common_valid_correlation_features": len(common_corr_features),
                "common_valid_mean_pearson": float(np.mean(common_pearson)) if common_pearson else None,
                "common_feature_mse_features": len(common_features),
                "common_feature_mean_mse": float(np.mean(common_mse)) if common_mse else None,
                "undefined_correlation_features_excluded": len(common_features) - len(common_corr_features),
                "common_detection_ap_features": len(common_ap_features),
                "common_mean_average_precision": float(np.mean(common_ap)) if common_ap else None,
                "undefined_detection_ap_features_excluded": len(common_features) - len(common_ap_features),
                "common_detection_auroc_features": len(common_auroc_features),
                "common_mean_auroc": float(np.mean(common_auroc)) if common_auroc else None,
                "undefined_detection_auroc_features_excluded": len(common_features) - len(common_auroc_features)})
        common_modality.append({"dataset_id": dataset_id, "modality": modality,
            "evidence": evidence, "observed_truth": observed,
            "common_spatial_ids": common_spatial, "common_feature_ids": common_features,
            "common_valid_correlation_feature_ids": common_corr_features, "cases": per_case,
            "common_detection_ap_feature_ids": common_ap_features,
            "common_detection_auroc_feature_ids": common_auroc_features,
            "claim": "per-case modality metrics summarized on common spatial and feature axes; Pearson/AP/AUROC summaries use only features defined in every case, MSE summaries use the common complete feature axis; no cross-dataset ranking"})
    label_groups = {}
    for item in label_cases:
        kind = item["truth"]["label_kind"]
        label_groups.setdefault((item["dataset_id"], item["mapping"].task, kind), []).append(item)
    common_labels = []
    for (dataset_id, task, label_kind), items in sorted(label_groups.items()):
        if len(items) < 2:
            continue
        if task == "spot_capacity":
            predicted_ids = [set(item["mapping"].spatial_ids) for item in items]
            annotated_ids = [set(item["truth"]["spatial_label_proportions"]) for item in items]
            candidates = set.intersection(*predicted_ids, *annotated_ids)
            consistent_ids = sorted(spot_id for spot_id in candidates
                if all(item["truth"]["spatial_label_proportions"][spot_id]
                       == items[0]["truth"]["spatial_label_proportions"][spot_id] for item in items))
            consistent_set = set(consistent_ids)
            assignments = []
            for item in items:
                by_spot = {}
                for spot_id, reference_id in zip(item["mapping"].spatial_ids, item["mapping"].reference_ids):
                    if spot_id in consistent_set:
                        by_spot.setdefault(spot_id, []).append(reference_id)
                assignments.append(by_spot)
            selected_references = {reference_id for by_spot in assignments
                                   for references in by_spot.values() for reference_id in references}
            common_reference_ids = {reference_id for reference_id in selected_references
                if all(reference_id in item["truth"]["reference_labels"] for item in items)
                and len({item["truth"]["reference_labels"][reference_id] for item in items}) == 1}
            shared_ids = [spot_id for spot_id in consistent_ids
                if all(all(reference_id in common_reference_ids for reference_id in by_spot[spot_id])
                       for by_spot in assignments)]
            shared_set = set(shared_ids)
            per_case = []
            for item in items:
                selected = [(spot, ref, score) for spot, ref, score in zip(
                    item["mapping"].spatial_ids, item["mapping"].reference_ids, item["mapping"].scores)
                    if spot in shared_set]
                subset = MappingResult(tuple(row[0] for row in selected), tuple(row[1] for row in selected),
                    tuple(row[2] for row in selected), "spot_capacity", item["mapping"].provenance) if selected else None
                subset_truth = {"label_kind": label_kind,
                    "spatial_label_proportions": {spot: item["truth"]["spatial_label_proportions"][spot]
                                                   for spot in shared_ids},
                    "reference_labels": item["truth"]["reference_labels"]}
                if "label_provenance" in item["truth"]:
                    subset_truth["label_provenance"] = item["truth"]["label_provenance"]
                per_case.append({"case_id": item["case_id"], "method": item["method"],
                    "method_provenance": item["method_provenance"],
                    "metrics": label_transfer_metrics(subset, subset_truth) if subset else None})
            common_labels.append({"dataset_id": dataset_id, "task": task, "label_kind": label_kind,
                "common_spatial_ids": shared_ids,
                "truth_disagreement_excluded": len(candidates) - len(consistent_ids),
                "reference_label_disagreement_or_missing_excluded": len(consistent_ids) - len(shared_ids),
                "cases": per_case,
                "claim": "per-spot label composition divergence on the common annotated domain; auxiliary evidence, not identity accuracy"})
            continue
        predicted_ids = [set(item["mapping"].spatial_ids) for item in items]
        annotated_ids = [set(item["truth"]["spatial_labels"]) for item in items]
        candidates = set.intersection(*predicted_ids, *annotated_ids)
        consistent_ids = sorted(spatial_id for spatial_id in candidates
            if len({item["truth"]["spatial_labels"][spatial_id] for item in items}) == 1)
        assignments = [dict(zip(item["mapping"].spatial_ids, item["mapping"].reference_ids)) for item in items]
        selected_references = {assignments[index][spatial_id]
            for spatial_id in consistent_ids for index in range(len(items))}
        consistent_reference_ids = {reference_id for reference_id in selected_references
            if all(reference_id in item["truth"]["reference_labels"] for item in items)
            and len({item["truth"]["reference_labels"][reference_id] for item in items}) == 1}
        reference_domain = set.intersection(*(set(item["truth"]["reference_labels"]) for item in items))
        consistent_reference_ids &= reference_domain
        shared_ids = [spatial_id for spatial_id in consistent_ids
            if all(assignments[index][spatial_id] in consistent_reference_ids for index in range(len(items)))]
        if not shared_ids:
            common_labels.append({"dataset_id": dataset_id, "label_kind": label_kind,
                "common_spatial_ids": [], "cases": [],
                "claim": "no common query/reference label domain could be evaluated"})
            continue
        per_case = []
        for item, assignment in zip(items, assignments):
            selected_ids = shared_ids
            subset = MappingResult(tuple(selected_ids), tuple(assignment[spatial_id] for spatial_id in selected_ids),
                tuple(dict(zip(item["mapping"].spatial_ids, item["mapping"].scores))[spatial_id]
                      for spatial_id in selected_ids), "cell_unique", item["mapping"].provenance)
            subset_truth = {"label_kind": label_kind,
                "spatial_labels": {spatial_id: item["truth"]["spatial_labels"][spatial_id]
                                   for spatial_id in selected_ids},
                "reference_labels": item["truth"]["reference_labels"]}
            if "label_provenance" in item["truth"]:
                subset_truth["label_provenance"] = item["truth"]["label_provenance"]
            per_case.append({"case_id": item["case_id"], "method": item["method"],
                "method_provenance": item["method_provenance"],
                "metrics": label_transfer_metrics(subset, subset_truth)})
        common_labels.append({"dataset_id": dataset_id, "task": task, "label_kind": label_kind,
            "common_spatial_ids": shared_ids,
            "truth_disagreement_excluded": len(candidates) - len(consistent_ids),
            "reference_label_disagreement_or_missing_excluded": len(consistent_ids) - len(shared_ids),
            "cases": per_case,
            "claim": "categorical label agreement on the common query cells scored by every method; auxiliary evidence, not cell identity accuracy"})
    report = {"code_version": code_identity(), "cases": results, "total": len(results), "scored": sum(r["status"] == "evaluated" for r in results),
              "common_domain_identity_comparisons": common_domain,
              "common_domain_modality_comparisons": common_modality,
              "common_domain_label_comparisons": common_labels,
              "undefined_or_failed_scores_filled": False, "composite_ranking": None,
              "claim": "separate per-case identity, categorical-label and declared modality evidence; no cross-dataset universal ranking"}
    write_json(output_path, report)
    return report
