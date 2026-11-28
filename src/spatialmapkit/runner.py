"""Run workers under an enforced wall-time and sampled process-tree RSS budget."""
import json
import os
from pathlib import Path
import subprocess
import shutil
import sys
import time

import psutil

from .errors import ResourceLimit
from .resources import Budget
from .workflow import inspect_run, write_json


def _configure_device_visibility(env, config):
    """Keep accelerators hidden for CPU runs, but honor explicit GPU/auto routes."""
    method = config.get("method")
    if method in {"tangram", "scvi_latent"}:
        requested = config.get("method_parameters", {}).get("accelerator", "cpu")
    else:
        requested = config.get("device", "cpu")
    if requested == "cpu":
        env["CUDA_VISIBLE_DEVICES"] = ""
    return requested


def stop_tree(process):
    try:
        root = psutil.Process(process.pid)
        children = root.children(recursive=True)
        for child in reversed(children):
            try:
                child.kill()
            except psutil.NoSuchProcess:
                pass
        root.kill()
    except psutil.NoSuchProcess:
        pass
    process.wait()


def run_bounded(config_path, config, *, worker_module="spatialmapkit.worker", inspection=None):
    if worker_module not in {"spatialmapkit.worker", "spatialmapkit.platform_worker", "spatialmapkit.reconstruction_worker", "spatialmapkit.morphology_worker", "spatialmapkit.gex_grid_worker", "spatialmapkit.segmentation_worker", "spatialmapkit.segmentation_spot_worker", "spatialmapkit.segmentation_evaluation_worker", "spatialmapkit.labelme_worker", "spatialmapkit.image_crop_registration_worker", "spatialmapkit.xenium_image_stage_worker", "spatialmapkit.xenium_image_audit_worker", "spatialmapkit.visium_hd_region_worker", "spatialmapkit.slidetags_split_worker", "spatialmapkit.grid_tsv_stage_worker", "spatialmapkit.grid_tsv_audit_worker", "spatialmapkit.paired_reference_worker", "spatialmapkit.paired_assay_holdout_worker", "spatialmapkit.paired_audit_worker", "spatialmapkit.paired_cohort_worker", "spatialmapkit.paired_cohort_audit_worker", "spatialmapkit.paired_spatial_subquery_worker", "spatialmapkit.paired_assignment_transfer_worker", "spatialmapkit.spatial_feature_holdout_worker", "spatialmapkit.spot_rna_holdout_worker", "spatialmapkit.random_unique_control_worker", "spatialmapkit.random_null_evaluation_worker", "spatialmapkit.spatial_protein_pattern_evaluation_worker", "spatialmapkit.modality_comparison_worker", "spatialmapkit.snare_control_worker", "spatialmapkit.benchmark_run_worker", "spatialmapkit.benchmark_evaluation_worker", "spatialmapkit.feature_link_worker", "spatialmapkit.multiome_reference_worker", "spatialmapkit.spatial_atac_truth_worker", "spatialmapkit.dbitplus_worker", "spatialmapkit.cytospace_score_graph_worker"}:
        raise ValueError("unregistered bounded operation worker")
    if inspection is None:
        inspection = inspect_run(config)
    budget = Budget(**config.get("budget", {}))
    env = os.environ.copy()
    # Workers launched from a source checkout must import the same package
    # revision as the supervising process, even when the checkout is not
    # installed into the selected interpreter.
    source_root = str(Path(__file__).resolve().parents[1])
    env["PYTHONPATH"] = os.pathsep.join(
        part for part in (source_root, env.get("PYTHONPATH", "")) if part)
    for name in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
        env[name] = str(budget.threads)
    env["PYTHONDONTWRITEBYTECODE"] = "1"
    env["TF_NUM_INTRAOP_THREADS"] = str(budget.threads)
    env["TF_NUM_INTEROP_THREADS"] = "1"
    accelerator_requested = _configure_device_visibility(env, config)
    started, peak = time.monotonic(), 0
    last_disk_check = started
    available_at_preflight = int(inspection.get("resource_preflight", {}).get("available_memory_bytes", 0))
    aggregate_drop_fraction = inspection.get("aggregate_memory_drop_fraction")
    aggregate_available_floor = (int(available_at_preflight * (1 - aggregate_drop_fraction))
        if available_at_preflight and aggregate_drop_fraction is not None else None)
    minimum_available = available_at_preflight or None
    snapshot_path = Path(config["output"]).with_name(Path(config["output"]).name + ".submitted.json")
    write_json(snapshot_path, config)
    log_path = Path(config["output"]).with_name(Path(config["output"]).name + ".worker.log")
    with log_path.open("x", encoding="utf-8") as log:
        process = subprocess.Popen([sys.executable, "-m", worker_module, str(snapshot_path)],
                                   env=env, stdout=log, stderr=subprocess.STDOUT)
    reason = None
    affinity = None
    affinity_status = "unsupported"
    try:
        root = psutil.Process(process.pid)
        if hasattr(root, "cpu_affinity"):
            try:
                available_cpus = root.cpu_affinity()
                if available_cpus:
                    # Spread concurrent workers instead of pinning each to the first CPU.
                    start = process.pid % len(available_cpus)
                    selected = [available_cpus[(start + offset) % len(available_cpus)]
                                for offset in range(min(budget.threads, len(available_cpus)))]
                    root.cpu_affinity(selected)
                    affinity = root.cpu_affinity()
                    affinity_status = "enforced"
            except (psutil.NoSuchProcess, psutil.AccessDenied, OSError):
                affinity_status = "unavailable_or_worker_exited"
        while process.poll() is None:
            rss = 0
            try:
                for item in [root] + root.children(recursive=True):
                    try:
                        rss += item.memory_info().rss
                    except (psutil.NoSuchProcess, psutil.AccessDenied):
                        pass
            except psutil.NoSuchProcess:
                pass
            peak = max(peak, rss)
            if rss > budget.memory_gib * 1024**3:
                reason = "process-tree RSS exceeded declared memory budget"
            else:
                available_now = int(psutil.virtual_memory().available)
                minimum_available = available_now if minimum_available is None else min(minimum_available, available_now)
                if (available_at_preflight and aggregate_drop_fraction is not None
                        and available_now < aggregate_available_floor):
                    reason = "aggregate MemAvailable drop exceeded the supervised job allowance"
            if reason is None and time.monotonic() - started > budget.timeout_seconds:
                reason = "wall time exceeded declared timeout"
            if time.monotonic() - last_disk_check >= 1:
                output = Path(config["output"])
                output_bytes = sum(path.stat().st_size for path in output.rglob("*") if path.is_file()) if output.exists() else 0
                if output_bytes > budget.max_output_gib * 1024**3:
                    reason = "output files exceeded declared disk budget"
                elif shutil.disk_usage(output.parent).free < budget.disk_gib * 1024**3:
                    reason = "free disk fell below declared reserve"
                last_disk_check = time.monotonic()
            if reason:
                stop_tree(process)
                break
            time.sleep(0.2)
    except BaseException:
        stop_tree(process)
        raise
    output = Path(config["output"])
    output_bytes = sum(path.stat().st_size for path in output.rglob("*") if path.is_file()) if output.exists() else 0
    if reason is None and output_bytes > budget.max_output_gib * 1024**3:
        reason = "output files exceeded declared disk budget"
    if reason is None and shutil.disk_usage(output.parent).free < budget.disk_gib * 1024**3:
        reason = "free disk fell below declared reserve"
    monitor = {"worker_exit_code": process.returncode, "sampled_peak_tree_rss_bytes": peak,
               "sample_interval_seconds": 0.2, "wall_seconds": time.monotonic() - started,
               "estimated_working_bytes": inspection.get("estimated_working_bytes"),
               "available_memory_bytes_at_preflight": available_at_preflight or None,
               "aggregate_memory_drop_fraction": aggregate_drop_fraction,
               "aggregate_available_floor_bytes": aggregate_available_floor,
               "minimum_sampled_available_memory_bytes": minimum_available,
               "termination_reason": reason, "worker_log": str(log_path), "output_bytes": output_bytes,
               "accelerator_requested": accelerator_requested,
               "cuda_visible_devices": ("disabled" if env.get("CUDA_VISIBLE_DEVICES") == ""
                                        else env.get("CUDA_VISIBLE_DEVICES", "runtime default")),
               "cpu_affinity": affinity, "cpu_affinity_status": affinity_status}
    if output.is_dir():
        write_json(output / "resource_usage.json", monitor)
    write_json(output.with_name(output.name + ".supervisor.json"), monitor)
    if reason:
        raise ResourceLimit(reason)
    if process.returncode != 0:
        raise ResourceLimit(f"worker failed with exit code {process.returncode}; inspect retained failure output")
    return json.loads((output / "result.json").read_text(encoding="utf-8"))
