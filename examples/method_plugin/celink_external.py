"""Run pinned CelLink UOT and export its native transport as a score graph.

This is an adapted RNA-to-RNA application of CelLink 0.1.5. The project-side
exact spot-capacity decoder is a separate transformation of its native soft
transport. Run the producer in a separately licensed, resource-supervised
environment; no evaluator truth is read here.
"""
from importlib.metadata import version
import argparse
import importlib
import json
import os
from pathlib import Path
import psutil
import shutil
import subprocess
import sys
import time

PROJECT_SRC = Path(__file__).resolve().parents[2] / "src"
if str(PROJECT_SRC) not in sys.path:
    sys.path.insert(0, str(PROJECT_SRC))

import anndata as ad
import numpy as np
import pandas as pd
from threadpoolctl import threadpool_limits

from spatialmapkit.data import matrix_storage
from spatialmapkit.errors import ResourceLimit
from spatialmapkit import __version__ as spatialmapkit_version
from spatialmapkit.resources import Budget, preflight
from spatialmapkit.score_io import write_score_graph
from spatialmapkit.workflow import write_json


CELINK_VERSION = "0.1.5"


def runtime_cache_root(executable=None):
    """Return the active Python environment root for method-local caches."""
    executable = Path(executable or sys.executable).absolute()
    return executable.parent.parent


def project_source_identity():
    root = PROJECT_SRC.parent
    commit = subprocess.run(["git", "-C", str(root), "rev-parse", "HEAD"],
        check=True, capture_output=True, text=True).stdout.strip()
    dirty = bool(subprocess.run(["git", "-C", str(root), "status", "--porcelain"],
        check=True, capture_output=True, text=True).stdout.strip())
    return {"spatialmapkit_version": spatialmapkit_version,
        "spatialmapkit_commit": commit, "spatialmapkit_worktree_dirty": dirty}


def select_cpu_affinity(available_cpus, threads):
    selected = list(available_cpus[:threads])
    if len(selected) != threads:
        raise ResourceLimit("the declared CPU budget cannot be enforced on the available CPU set")
    return selected


def record_launch_failure(output, status_path, log_path, inspection, reason,
                          *, worker_exit_code=None, affinity=None):
    record = {"worker_exit_code": worker_exit_code,
        "sampled_peak_tree_rss_bytes": 0, "sample_interval_seconds": 0.2,
        "wall_seconds": 0.0, "termination_reason": reason,
        "worker_log": str(log_path), "output_bytes": 0,
        "cpu_affinity": affinity or [], "cpu_affinity_status": "not_enforced"}
    write_json(status_path, record)
    write_json(Path(output).with_name(Path(output).name + ".failure.json"), {
        "status": "failed", "reason": reason, "worker_exit_code": worker_exit_code,
        "log": str(log_path), "preflight": inspection})
    return record


def load_celink():
    if version("cellink-luo") != CELINK_VERSION:
        raise RuntimeError(f"this producer requires cellink-luo=={CELINK_VERSION}")
    utilities = importlib.import_module("cellink.utils")
    shim_used = not hasattr(utilities, "cosine_distance")
    if shim_used:
        def unused_cosine_distance(*_args, **_kwargs):
            raise RuntimeError("the pinned corr route must not call the missing cosine_distance symbol")
        utilities.cosine_distance = unused_cosine_distance
    module = importlib.import_module("cellink.model")
    return module, shim_used


def restore_transport_axes(transport, target_order, reference_order, n_target, n_reference):
    transport = np.asarray(transport)
    target_order = np.asarray(target_order, dtype=np.int64)
    reference_order = np.asarray(reference_order, dtype=np.int64)
    if transport.shape != (n_target, n_reference):
        raise ValueError("native CelLink transport has unexpected dimensions")
    if (target_order.shape != (n_target,) or reference_order.shape != (n_reference,)
            or not np.array_equal(np.sort(target_order), np.arange(n_target))
            or not np.array_equal(np.sort(reference_order), np.arange(n_reference))):
        raise ValueError("CelLink partitions do not cover each frozen axis exactly once")
    restored = np.empty_like(transport)
    restored[np.ix_(target_order, reference_order)] = transport
    return restored


def validate_transport(transport):
    values = np.asarray(transport)
    if values.ndim != 2 or not np.isfinite(values).all() or (values < 0).any():
        raise ValueError("native CelLink transport must be a finite nonnegative matrix")
    row_mass = values.sum(axis=1)
    if (row_mass <= 0).any():
        raise ValueError("native CelLink transport contains a target without positive support")
    return {"target_row_mass_min": float(row_mass.min()),
            "target_row_mass_max": float(row_mass.max()),
            "target_row_mass_zero_count": int(np.count_nonzero(row_mass == 0))}


def estimate_working_bytes(target, reference, n_shared):
    pairs = int(target.n_obs) * int(reference.n_obs)
    method_bytes = 8 * (
        int(reference.n_obs) * int(reference.n_vars)
        + int(target.n_obs) * int(target.n_vars)
        + 3 * pairs
        + int(target.n_obs) * int(reference.n_vars)
        + int(target.n_obs) * n_shared
        + int(reference.n_obs) * n_shared
    )
    # The common score-graph writer materializes two int64 axes and one float64
    # score for every positive transport edge. Use complete support as the
    # pre-run upper bound; never truncate the native graph to fit a budget.
    graph_arrays = 24 * pairs
    return method_bytes + graph_arrays + 2 * 1024**3


def export_score_graph(graph_dir, transport, spatial_ids, reference_ids, features,
                       environment, parameters):
    values = np.asarray(transport)
    rows, columns = np.nonzero(values > 0)
    write_score_graph(graph_dir, row_indices=rows, column_indices=columns,
        scores=values[rows, columns], spatial_ids=spatial_ids,
        reference_ids=reference_ids, method_id="CelLink",
        source_version="cellink-luo==0.1.5", score_semantics="transport",
        adaptation=("RNA-to-RNA application of native CelLink reciprocal UOT; CP10K/log1p "
            "normalization uses only frozen mapping features; all positive native transport "
            "edges are retained; SpatialMapKit exact capacity decoding is separate."),
        environment=environment, method_parameters=parameters, feature_ids=features)
    return int(len(rows))


def inspect_inputs(spatial_path, reference_path, output_dir, budget):
    spatial_path, reference_path = Path(spatial_path).resolve(), Path(reference_path).resolve()
    output_dir = Path(output_dir)
    if (not spatial_path.is_file() or not reference_path.is_file() or output_dir.exists()
            or not output_dir.parent.is_dir()):
        raise ValueError("both H5AD inputs must exist and output must be new under an existing directory")
    spatial_info, reference_info = matrix_storage(str(spatial_path)), matrix_storage(str(reference_path))
    spatial = ad.read_h5ad(spatial_path, backed="r")
    reference = ad.read_h5ad(reference_path, backed="r")
    try:
        if not spatial.obs_names.is_unique or not reference.obs_names.is_unique:
            raise ValueError("CelLink inputs require unique frozen cell IDs")
        if not spatial.var_names.is_unique or not reference.var_names.is_unique:
            raise ValueError("CelLink inputs require unique frozen feature IDs")
        if "spatial" not in spatial.obsm:
            raise ValueError("spatial input lacks its registered coordinate axis")
        coordinates = np.asarray(spatial.obsm["spatial"], dtype=np.float64)
        if coordinates.shape != (spatial.n_obs, 2) or not np.isfinite(coordinates).all():
            raise ValueError("spatial coordinate axis must be finite n_obs × 2")
        reference_features = set(reference.var_names.astype(str))
        features = [str(feature) for feature in spatial.var_names if str(feature) in reference_features]
        if len(features) < 2:
            raise ValueError("fewer than two exact shared mapping features")
        estimated_bytes = estimate_working_bytes(spatial, reference, len(features))
    finally:
        spatial.file.close()
        reference.file.close()
    resources = preflight(estimated_bytes, budget, output_dir.parent)
    if estimated_bytes > resources["available_memory_bytes"] * 0.5:
        raise ResourceLimit("CelLink estimate must leave at least half of currently available memory free")
    return {"target_count": int(spatial_info["shape"][0]),
        "reference_count": int(reference_info["shape"][0]), "feature_count": len(features),
        "estimated_working_bytes": int(estimated_bytes), "estimate_not_measured": True,
        "truth_input_used": False, **resources}


def produce(spatial_path, reference_path, output_dir, max_working_bytes):
    output_dir = Path(output_dir)
    if output_dir.exists():
        raise FileExistsError(output_dir)
    if max_working_bytes <= 0:
        raise ValueError("max_working_bytes must be positive")
    import scanpy as sc
    celink_model, shim_used = load_celink()
    spatial = ad.read_h5ad(spatial_path)
    reference = ad.read_h5ad(reference_path)
    if not spatial.obs_names.is_unique or not reference.obs_names.is_unique:
        raise ValueError("CelLink inputs require unique frozen cell IDs")
    if not spatial.var_names.is_unique or not reference.var_names.is_unique:
        raise ValueError("CelLink inputs require unique frozen feature IDs")
    if "spatial" not in spatial.obsm:
        raise ValueError("spatial input lacks its registered coordinate axis")
    reference_features = set(reference.var_names.astype(str))
    features = [str(feature) for feature in spatial.var_names if str(feature) in reference_features]
    estimated_bytes = estimate_working_bytes(spatial, reference, len(features))
    if estimated_bytes > max_working_bytes:
        raise MemoryError(f"conservative complete-support estimate {estimated_bytes} exceeds declared cap")
    coordinates = np.asarray(spatial.obsm["spatial"], dtype=np.float64)
    if coordinates.shape != (spatial.n_obs, 2) or not np.isfinite(coordinates).all():
        raise ValueError("spatial coordinate axis must be finite n_obs × 2")

    # Strip annotations so the pinned method uses its native no-cell-type UOT
    # branch. Normalize only the frozen mapping feature axes; held-out features
    # are absent from both producer inputs.
    full_target = ad.AnnData(spatial.X.copy(),
        obs=pd.DataFrame(index=spatial.obs_names.copy()),
        var=pd.DataFrame(index=spatial.var_names.astype(str)),
        obsm={"spatial": coordinates.copy()})
    full_reference = ad.AnnData(reference.X.copy(),
        obs=pd.DataFrame(index=reference.obs_names.copy()),
        var=pd.DataFrame(index=reference.var_names.astype(str)))
    sc.pp.normalize_total(full_target, target_sum=10000)
    sc.pp.log1p(full_target)
    sc.pp.normalize_total(full_reference, target_sum=10000)
    sc.pp.log1p(full_reference)
    shared_target = full_target[:, features].copy()
    shared_reference = full_reference[:, features].copy()
    if hasattr(shared_target.X, "toarray"):
        shared_target.X = shared_target.X.toarray()
    if hasattr(shared_reference.X, "toarray"):
        shared_reference.X = shared_reference.X.toarray()

    started = time.monotonic()
    parameters = {"wt1": 0.3, "wt2": 0.3, "n_neighbors": 10, "lambd": 0.005,
        "matching_ratio": 1, "reg": 0.005, "reg_m1": [20, 0.1],
        "reg_m2": [0.1, 20], "numItermax": 1000, "metric": "corr",
        "iterative": True, "sparse": False, "BOT": True, "partition_seed": 100}
    with threadpool_limits(limits=1):
        model = celink_model.Cellink(full_target, full_reference, shared_target,
            shared_reference, partition=True)
        model.split_into_batches([shared_target, shared_reference],
            maximum_batch_size=max(spatial.n_obs, reference.n_obs), seed=100, verbose=True)
        model.alignment(**{key: value for key, value in parameters.items()
                           if key != "partition_seed"}, verbose=True)
    if len(model.partition1) != 1 or len(model.partition2) != 1:
        raise ValueError("CelLink produced multiple partitions; global score graph is undefined")
    transport = restore_transport_axes(model.cell_correspondence_partition1[0],
        model.partition1[0], model.partition2[0], spatial.n_obs, reference.n_obs)
    support = validate_transport(transport)
    output_dir.mkdir(parents=True)
    graph_dir = output_dir / "score_graph"
    project_identity = project_source_identity()
    environment = {"python": sys.version.split()[0], "scanpy": sc.__version__,
            "anndata": ad.__version__, "cellink_luo": CELINK_VERSION,
            "source_import_compatibility_shim": "fail-fast unused cosine_distance" if shim_used else "none",
            **project_identity}
    edge_count = export_score_graph(graph_dir, transport,
        spatial.obs_names.astype(str).tolist(), reference.obs_names.astype(str).tolist(),
        features, environment, parameters)
    report = {"status": "PASS", "method": "CelLink", "method_version": CELINK_VERSION,
        "adapted": True, "adaptation_label": "经改编",
        "mapping_output_type": "native_soft_transport_score_graph",
        "truth_input_used": False, "target_count": int(spatial.n_obs),
        "reference_count": int(reference.n_obs), "feature_count": len(features),
        **project_identity,
        "transport_shape": list(transport.shape), "native_support": support,
        "supported_edge_count": edge_count,
        "estimated_complete_support_working_bytes": int(estimated_bytes),
        "declared_working_bytes": int(max_working_bytes),
        "elapsed_seconds": time.monotonic() - started,
        "project_decoder": "exact spot-capacity decoder; changes native soft/unbalanced semantics"}
    write_json(output_dir / "producer_report.json", report)
    return report


def _attach_supervisor_record(report_path, record):
    report_path = Path(report_path)
    report = json.loads(report_path.read_text(encoding="utf-8"))
    report["supervisor"] = record
    with report_path.open("w", encoding="utf-8") as stream:
        json.dump(report, stream, ensure_ascii=False, indent=2, allow_nan=False)
        stream.write("\n")
    return report


def supervise(config):
    output = Path(config["output"]).resolve()
    budget = Budget(**config["producer_budget"])
    inspection = inspect_inputs(config["spatial"], config["reference"], output, budget)
    snapshot = output.with_name(output.name + ".submitted.json")
    log_path = output.with_name(output.name + ".worker.log")
    status_path = output.with_name(output.name + ".supervisor.json")
    worker_config = output.with_name(output.name + ".worker-config.json")
    write_json(snapshot, {"operation": "celink_external_producer", "config": config,
        "preflight": inspection})
    write_json(worker_config, config)
    runtime_root = runtime_cache_root()
    runtime_dirs = {"TMPDIR": runtime_root / "tmp",
        "MPLCONFIGDIR": runtime_root / "matplotlib",
        "NUMBA_CACHE_DIR": runtime_root / "numba-cache"}
    for directory in runtime_dirs.values():
        directory.mkdir(parents=True, exist_ok=True)
    env = os.environ.copy()
    env.update({"OMP_NUM_THREADS": "1", "OPENBLAS_NUM_THREADS": "1",
        "MKL_NUM_THREADS": "1", "NUMBA_NUM_THREADS": "1", "PYTHONDONTWRITEBYTECODE": "1",
        **{key: str(value) for key, value in runtime_dirs.items()}})
    start_time, peak = time.monotonic(), 0
    try:
        controller = psutil.Process()
        affinity = select_cpu_affinity(controller.cpu_affinity(), budget.threads)
        controller.cpu_affinity(affinity)
    except (psutil.Error, OSError, ResourceLimit) as exc:
        record_launch_failure(output, status_path, log_path, inspection,
            f"CPU affinity could not be enforced: {exc}")
        raise ResourceLimit("CPU affinity could not be enforced; CelLink worker was not started") from exc
    try:
        with log_path.open("x", encoding="utf-8") as log:
            process = subprocess.Popen([sys.executable, str(Path(__file__).resolve()),
                "--worker-config", str(worker_config)], stdout=log, stderr=subprocess.STDOUT, env=env)
    except OSError as exc:
        record_launch_failure(output, status_path, log_path, inspection,
            f"CelLink worker launch failed: {exc}", affinity=affinity)
        raise RuntimeError("CelLink worker launch failed") from exc
    try:
        root = psutil.Process(process.pid)
        inherited_affinity = root.cpu_affinity()
    except (psutil.Error, OSError) as exc:
        worker_exit_code = process.wait()
        record_launch_failure(output, status_path, log_path, inspection,
            f"worker exited before CPU affinity verification: {exc}",
            worker_exit_code=worker_exit_code, affinity=affinity)
        raise RuntimeError("worker exited before CPU affinity verification") from exc
    if inherited_affinity != affinity:
        for child in root.children(recursive=True):
            try:
                child.kill()
            except (psutil.NoSuchProcess, psutil.AccessDenied, OSError):
                pass
        try:
            root.kill()
        except (psutil.NoSuchProcess, psutil.AccessDenied, OSError):
            pass
        worker_exit_code = process.wait()
        record_launch_failure(output, status_path, log_path, inspection,
            "worker did not inherit the declared CPU affinity",
            worker_exit_code=worker_exit_code, affinity=affinity)
        raise ResourceLimit("worker did not inherit the declared CPU affinity")
    reason = None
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
        elapsed = time.monotonic() - start_time
        output_bytes = sum(item.stat().st_size for item in output.rglob("*") if item.is_file()) if output.exists() else 0
        if rss > budget.memory_gib * 1024**3:
            reason = "process-tree RSS exceeded declared memory budget"
        elif elapsed > budget.timeout_seconds:
            reason = "wall time exceeded declared timeout"
        elif output_bytes > budget.max_output_gib * 1024**3:
            reason = "producer outputs exceeded declared output budget"
        elif shutil.disk_usage(output.parent).free < budget.disk_gib * 1024**3:
            reason = "free disk fell below declared reserve"
        if reason:
            for child in reversed(root.children(recursive=True)):
                try:
                    child.kill()
                except (psutil.NoSuchProcess, psutil.AccessDenied, OSError):
                    pass
            try:
                root.kill()
            except (psutil.NoSuchProcess, psutil.AccessDenied, OSError):
                pass
            process.wait()
            break
        time.sleep(0.2)
    output_bytes = sum(item.stat().st_size for item in output.rglob("*") if item.is_file()) if output.exists() else 0
    report_path = output / "producer_report.json"
    if not reason and process.returncode == 0 and not report_path.is_file():
        reason = "worker exited successfully without a producer report"
    record = {"worker_exit_code": process.returncode,
        "sampled_peak_tree_rss_bytes": peak, "sample_interval_seconds": 0.2,
        "wall_seconds": time.monotonic() - start_time, "termination_reason": reason,
        "worker_log": str(log_path), "output_bytes": output_bytes,
        "cpu_affinity": affinity,
        "cpu_affinity_status": "enforced"}
    write_json(status_path, record)
    if reason or process.returncode != 0:
        write_json(output.with_name(output.name + ".failure.json"), {
            "status": "failed", "reason": reason or "worker_nonzero_exit",
            "worker_exit_code": process.returncode, "log": str(log_path),
            "preflight": inspection})
    if report_path.is_file():
        _attach_supervisor_record(report_path, record)
    if reason or process.returncode != 0:
        raise RuntimeError(reason or f"CelLink producer worker exited with code {process.returncode}")
    return json.loads(report_path.read_text(encoding="utf-8"))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--spatial", type=Path)
    parser.add_argument("--reference", type=Path)
    parser.add_argument("--output", type=Path)
    parser.add_argument("--memory-gib", type=float, default=48)
    parser.add_argument("--disk-gib", type=float, default=20)
    parser.add_argument("--timeout-seconds", type=int, default=86400)
    parser.add_argument("--max-output-gib", type=float, default=15)
    parser.add_argument("--worker-config", type=Path, help=argparse.SUPPRESS)
    args = parser.parse_args()
    if args.worker_config:
        config = json.loads(args.worker_config.read_text(encoding="utf-8"))
        produce(config["spatial"], config["reference"], config["output"],
            int(config["producer_budget"]["memory_gib"] * 1024**3))
        return
    if any(value is None for value in (args.spatial, args.reference, args.output)):
        parser.error("--spatial, --reference, and --output are required")
    if not np.isfinite(args.memory_gib) or min(args.memory_gib, args.disk_gib, args.max_output_gib) <= 0:
        parser.error("resource limits must be finite and positive")
    if args.timeout_seconds < 1:
        parser.error("--timeout-seconds must be positive")
    producer_budget = Budget(memory_gib=args.memory_gib, disk_gib=args.disk_gib,
        threads=1, timeout_seconds=args.timeout_seconds, max_output_gib=args.max_output_gib)
    config = {"spatial": str(args.spatial.resolve()), "reference": str(args.reference.resolve()),
        "output": str(args.output.resolve()), "producer_budget": {
            "memory_gib": producer_budget.memory_gib, "disk_gib": producer_budget.disk_gib,
            "threads": producer_budget.threads, "timeout_seconds": producer_budget.timeout_seconds,
            "max_output_gib": producer_budget.max_output_gib}}
    print(json.dumps(supervise(config), ensure_ascii=False, indent=2), flush=True)


if __name__ == "__main__":
    main()
