"""Run pinned upstream SWOT and export native transport scores as a score graph.

Reads only the supplied truth-free spatial and reference H5ADs. It never reads
the independent capacity or evaluation files.
"""
import argparse
import importlib.metadata
import json
import platform
import os
import psutil
import shutil
import subprocess
import sys
import time
from pathlib import Path

try:
    import resource
except ImportError:  # The adapter's tests also run under native Windows Python.
    resource = None

import anndata as ad
import numpy as np
import pandas as pd
from scipy import sparse

SWOT_COMMIT = "cb364d2e3716bea606b79ff2ea54f0a07a3db477"
PARAMETERS = {
    "api": "SWOTscsm.compute_transportplan",
    "knn_scale_method": "MinMaxScaler", "save_dis": True, "Spa_cost": True,
    "knn_metric_d12": "correlation", "n_neighbors_cell": 5,
    "n_neighbors_spot": 5, "n_neighbors_pos": 5,
    "cluster": "cell_types", "cluster_method": "Leiden",
    "resolu_cluster": 0.2, "verbose": False,
    "ps_bandwidth": 0.1, "sp_bandwidth": 0.1,
    "save_sw": True, "roh_indiff": 10, "roh_outsam": 10,
    "cost2": None, "alpha": 0.1, "lamda": 10.0, "ent_reg": 0.1,
    "initdis_method": "minus", "save_swusot": True, "use_gpu": False,
    "swot_internal_numItermax": 5,
}


def estimate_peak_working_bytes(n_spots, n_cells, n_features):
    """Bound peak dense arrays by the pinned upstream execution phases.

    SWOT retains the normalized cell-distance matrix while building later costs.
    Its cell-distance phase can hold the Dijkstra result, MinMaxScaler result,
    and rounded DataFrame backing array together. The transport phase has one
    squared cell-distance temporary plus several cell-by-spot intermediates.
    An 8-GiB allowance covers Python, sparse graphs, and allocator overhead.
    """
    expression = 8 * n_features * (n_spots + n_cells)
    cell_square = 8 * n_cells * n_cells
    spot_square = 8 * n_spots * n_spots
    cross = 8 * n_cells * n_spots
    allowance = 8 * 1024**3
    phases = {
        "cell_distance_build": 3 * cell_square + 2 * expression + allowance,
        "cross_distance_build": cell_square + 3 * cross + 2 * expression + allowance,
        "spatial_cost_build": cell_square + 4 * spot_square + 2 * expression + allowance,
        "structured_transport": 2 * cell_square + 10 * cross + 2 * spot_square
            + 2 * expression + allowance,
    }
    return max(phases.values()), phases


def validate_expected_axes(preflight, expected_axes):
    actual_names = {
        "spatial_units": "spatial_units",
        "reference_cells": "reference_cells",
        "shared_features": "shared_features",
    }
    mismatches = {
        key: {"expected": int(value), "actual": int(preflight[actual_names[key]])}
        for key, value in expected_axes.items()
        if value is not None and key in actual_names
        and int(value) != int(preflight[actual_names[key]])
    }
    if mismatches:
        raise ValueError(f"frozen input axis sizes changed: {mismatches}")


def read_inputs(spatial_path, reference_path, annotation_h5ad=None,
                annotation_column="CellType"):
    spatial = ad.read_h5ad(spatial_path, backed="r")
    reference = ad.read_h5ad(reference_path, backed="r")
    for label, data in (("spatial", spatial), ("reference", reference)):
        if not data.obs_names.is_unique or not data.var_names.is_unique:
            raise ValueError(f"{label} observation and feature IDs must be unique")
        if data.n_obs == 0 or data.n_vars == 0:
            raise ValueError(f"{label} H5AD must be nonempty")
    if "spatial" not in spatial.obsm:
        raise ValueError("spatial H5AD requires obsm['spatial'] coordinates")
    if "cell_types" not in reference.obs and annotation_h5ad is not None:
        annotations = ad.read_h5ad(annotation_h5ad, backed="r")
        try:
            if not annotations.obs_names.is_unique:
                raise ValueError("annotation H5AD observation IDs must be unique")
            if annotation_column not in annotations.obs:
                raise ValueError(f"annotation H5AD requires column {annotation_column!r}")
            if set(annotations.obs_names.astype(str)) != set(reference.obs_names.astype(str)):
                raise ValueError("annotation H5AD IDs must exactly match the complete reference axis")
            labels = annotations.obs[annotation_column]
            labels.index = annotations.obs_names.astype(str)
            reference.obs["cell_types"] = labels.reindex(reference.obs_names.astype(str)).to_numpy()
        finally:
            annotations.file.close()
    if "cell_types" not in reference.obs or reference.obs["cell_types"].isna().any():
        raise ValueError("reference H5AD requires nonmissing cell_types annotation or an exact-ID annotation H5AD")
    reference_features = set(reference.var_names.astype(str))
    shared = [f for f in spatial.var_names.astype(str) if f in reference_features]
    if len(shared) < 2:
        raise ValueError("SWOT requires at least two exact shared feature IDs")
    coordinates = np.asarray(spatial.obsm["spatial"], dtype=np.float64)
    if coordinates.shape != (spatial.n_obs, 2) or not np.isfinite(coordinates).all():
        raise ValueError("coordinates must be finite n_obs × 2 values")
    n_spots, n_cells, n_features = spatial.n_obs, reference.n_obs, len(shared)
    estimated, phase_estimates = estimate_peak_working_bytes(n_spots, n_cells, n_features)
    return spatial, reference, shared, coordinates, {
        "spatial_units": int(n_spots), "reference_cells": int(n_cells),
        "shared_features": int(n_features),
        "shared_feature_order": "spatial H5AD order; exact ID intersection",
        "reference_celltype_count": int(reference.obs["cell_types"].nunique()),
        "estimated_working_bytes": int(estimated),
        "peak_estimate_by_phase_bytes": {key: int(value) for key, value in phase_estimates.items()},
        "estimate_not_measured": True,
    }


def dense_values(data, features):
    value = data[:, features].X
    result = value.toarray() if sparse.issparse(value) else np.asarray(value)
    result = np.asarray(result, dtype=np.float64)
    if not np.isfinite(result).all() or (result < 0).any():
        raise ValueError("expression inputs must be finite nonnegative values")
    return result


def git_identity(source_commit=None):
    if source_commit is not None:
        if len(source_commit) != 40 or any(char not in "0123456789abcdef" for char in source_commit):
            raise ValueError("adapter source commit must be a full lowercase Git commit ID")
        return source_commit, False
    repo = Path(__file__).resolve().parents[2]
    commit = subprocess.run(["git", "-C", str(repo), "rev-parse", "HEAD"],
                            check=True, capture_output=True, text=True).stdout.strip()
    dirty = bool(subprocess.run(["git", "-C", str(repo), "status", "--porcelain"],
                                check=True, capture_output=True, text=True).stdout.strip())
    return commit, dirty


def write_json(path, value):
    path.write_text(json.dumps(value, indent=2, ensure_ascii=False, allow_nan=False)+"\n",
                    encoding="utf-8")


def supervise(config_path):
    config = json.loads(config_path.read_text(encoding="utf-8"))
    output = Path(config["output"]).resolve()
    if output.exists() or not output.parent.is_dir():
        raise ValueError("output must be new and its parent directory must exist")
    budget = {key: config[key] for key in
              ("memory_gib", "disk_gib", "threads", "timeout_seconds", "max_output_gib")}
    if budget["threads"] != 8 or budget["memory_gib"] != 160 or budget["timeout_seconds"] != 86400:
        raise ValueError("SWOT producer must use the frozen eight-thread, 160-GiB, 24-hour budget")
    snapshot = output.with_name(output.name + ".submitted.json")
    log_path = output.with_name(output.name + ".worker.log")
    status_path = output.with_name(output.name + ".supervisor.json")
    failure_path = output.with_name(output.name + ".failure.json")
    if any(path.exists() for path in (snapshot, log_path, status_path, failure_path)):
        raise FileExistsError("SWOT supervisor artifacts already exist; refusing duplicate submission")
    available_memory = psutil.virtual_memory().available
    required_memory = 320 * 1024**3
    required_disk = budget["disk_gib"] * 1024**3
    available_cpus = sorted(psutil.Process().cpu_affinity())
    if available_memory < required_memory or shutil.disk_usage(output.parent).free < required_disk:
        raise RuntimeError("SWOT shared-host RAM or disk reserve gate is closed")
    if len(available_cpus) < budget["threads"]:
        raise RuntimeError("fewer available CPUs than the frozen SWOT thread budget")
    if config.get("adapter_source_commit") in (None, "PENDING_COMMIT"):
        config["adapter_source_commit"] = git_identity()[0]
    write_json(snapshot, {"config": config, "adapter_source_commit": config["adapter_source_commit"],
                          "preflight_available_memory_bytes": available_memory,
                          "preflight_cpu_affinity": available_cpus})
    environment = os.environ.copy()
    for name in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
                 "NUMEXPR_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
        environment[name] = str(budget["threads"])
    environment["PYTHONDONTWRITEBYTECODE"] = "1"
    environment["PYTHONUNBUFFERED"] = "1"
    for name in ("PYTHONHOME", "CONDA_PREFIX", "CONDA_DEFAULT_ENV", "CONDA_EXE",
                 "CONDA_PYTHON_EXE", "CONDA_SHLVL"):
        environment.pop(name, None)
    command = [sys.executable, str(Path(__file__).resolve()),
        "--spatial", config["spatial"], "--reference", config["reference"],
        "--annotation-h5ad", config["annotation_h5ad"],
        "--annotation-column", config["annotation_column"],
        "--adapter-source-commit", config["adapter_source_commit"],
        "--output-root", str(output), "--memory-gib", str(budget["memory_gib"]),
        "--expected-spatial-units", str(config["expected_spatial_units"]),
        "--expected-reference-cells", str(config["expected_reference_cells"]),
        "--expected-shared-features", str(config["expected_shared_features"])]
    started = time.monotonic()
    peak = 0
    reason = None
    with log_path.open("x", encoding="utf-8") as log:
        process = subprocess.Popen(command, stdout=log, stderr=subprocess.STDOUT, env=environment)
    root = psutil.Process(process.pid)
    try:
        root.cpu_affinity(available_cpus[:budget["threads"]])
    except (psutil.Error, OSError) as exc:
        root.kill()
        process.wait()
        raise RuntimeError(f"could not enforce SWOT CPU affinity: {exc}") from exc
    affinity = root.cpu_affinity()
    while process.poll() is None:
        try:
            tree = [root] + root.children(recursive=True)
        except psutil.Error:
            tree = [root]
        tree_rss = 0
        for item in tree:
            try:
                tree_rss += item.memory_info().rss
            except psutil.Error:
                pass
        peak = max(peak, tree_rss)
        elapsed = time.monotonic() - started
        output_bytes = sum(p.stat().st_size for p in output.rglob("*") if p.is_file()) if output.exists() else 0
        if peak > budget["memory_gib"] * 1024**3:
            reason = "process-tree RSS exceeded declared memory budget"
        elif elapsed > budget["timeout_seconds"]:
            reason = "wall time exceeded declared timeout"
        elif output_bytes > budget["max_output_gib"] * 1024**3:
            reason = "producer output exceeded declared budget"
        elif shutil.disk_usage(output.parent).free < required_disk:
            reason = "free disk fell below declared reserve"
        if reason:
            for child in reversed(root.children(recursive=True)):
                try:
                    child.kill()
                except psutil.Error:
                    pass
            root.kill()
            break
        time.sleep(0.5)
    return_code = process.wait()
    record = {"worker_exit_code": return_code, "sampled_peak_tree_rss_bytes": peak,
        "wall_seconds": time.monotonic() - started, "termination_reason": reason,
        "worker_log": str(log_path), "cpu_affinity": affinity,
        "cpu_affinity_status": "enforced", "preflight_start_available_memory_bytes": available_memory}
    write_json(status_path, record)
    if reason or return_code or not (output / "producer_result.json").is_file():
        write_json(failure_path, {"status": "failed", "reason": reason or "worker_nonzero_exit",
            "worker_exit_code": return_code, "supervisor": record})
        raise RuntimeError(reason or f"SWOT worker exited with code {return_code}")
    result_path = output / "producer_result.json"
    result = json.loads(result_path.read_text(encoding="utf-8"))
    result["supervisor"] = record
    write_json(result_path, result)
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--spatial", type=Path)
    parser.add_argument("--reference", type=Path)
    parser.add_argument("--annotation-h5ad", type=Path,
                        help="optional source-backed reference labels keyed by exact observation IDs")
    parser.add_argument("--annotation-column", default="CellType")
    parser.add_argument("--adapter-source-commit",
                        help="full commit ID for an immutable source snapshot executed outside its Git worktree")
    parser.add_argument("--output-root", type=Path)
    parser.add_argument("--memory-gib", type=float, default=16)
    parser.add_argument("--expected-spatial-units", type=int)
    parser.add_argument("--expected-reference-cells", type=int)
    parser.add_argument("--expected-shared-features", type=int)
    parser.add_argument("--inspect", action="store_true",
                        help="validate inputs and estimate memory without running SWOT")
    parser.add_argument("--config", type=Path,
                        help="run the frozen producer config under the resource supervisor")
    args = parser.parse_args()
    if args.config is not None:
        supervise(args.config)
        return
    if args.spatial is None or args.reference is None or args.output_root is None:
        parser.error("--spatial, --reference, and --output-root are required without --config")
    if args.memory_gib <= 0:
        parser.error("--memory-gib must be positive")
    if args.output_root.exists():
        raise SystemExit(f"refusing to overwrite existing output: {args.output_root}")
    if not args.spatial.is_file() or not args.reference.is_file():
        raise SystemExit("both spatial and reference H5AD inputs must exist")
    spatial, reference, features, xy, preflight = read_inputs(
        args.spatial, args.reference, args.annotation_h5ad, args.annotation_column)
    validate_expected_axes(preflight, {
        "spatial_units": args.expected_spatial_units,
        "reference_cells": args.expected_reference_cells,
        "shared_features": args.expected_shared_features,
    })
    preflight["memory_budget_bytes"] = int(args.memory_gib * 1024**3)
    if preflight["estimated_working_bytes"] > preflight["memory_budget_bytes"]:
        raise SystemExit("preflight estimate exceeds declared memory budget")
    print(json.dumps(preflight, indent=2))
    if args.inspect:
        return

    args.output_root.mkdir(parents=True)
    upstream = args.output_root / "upstream"
    upstream.mkdir()
    started = time.perf_counter()
    spatial_ids = spatial.obs_names.astype(str).tolist()
    reference_ids = reference.obs_names.astype(str).tolist()
    sc_values = dense_values(reference, features)
    st_values = dense_values(spatial, features)
    sc_meta = pd.DataFrame({"cell_types": reference.obs["cell_types"].astype(str).to_numpy()},
                           index=reference_ids)
    st_xy = pd.DataFrame(xy, index=spatial_ids, columns=["X", "Y"])
    reference.file.close()
    spatial.file.close()
    sc_exp = pd.DataFrame(sc_values.T, index=features, columns=reference_ids)
    st_exp = pd.DataFrame(st_values.T, index=features, columns=spatial_ids)

    from SWOT.swot import SWOTscsm
    model = SWOTscsm(sc_exp=sc_exp, sc_meta=sc_meta, st_exp=st_exp, st_xy=st_xy,
                     file_path=str(upstream)+"/", use_gpu=False)
    plan = model.compute_transportplan(
        knn_scale_method=PARAMETERS["knn_scale_method"], save_dis=PARAMETERS["save_dis"],
        Spa_cost=PARAMETERS["Spa_cost"], knn_metric_d12=PARAMETERS["knn_metric_d12"],
        n_neighbors_cell=PARAMETERS["n_neighbors_cell"],
        n_neighbors_spot=PARAMETERS["n_neighbors_spot"],
        n_neighbors_pos=PARAMETERS["n_neighbors_pos"], cluster=PARAMETERS["cluster"],
        cluster_method=PARAMETERS["cluster_method"], resolu_cluster=PARAMETERS["resolu_cluster"],
        verbose=PARAMETERS["verbose"], ps_bandwidth=PARAMETERS["ps_bandwidth"],
        sp_bandwidth=PARAMETERS["sp_bandwidth"], save_sw=PARAMETERS["save_sw"],
        roh_indiff=PARAMETERS["roh_indiff"], roh_outsam=PARAMETERS["roh_outsam"],
        cost2=PARAMETERS["cost2"], alpha=PARAMETERS["alpha"], lamda=PARAMETERS["lamda"],
        ent_reg=PARAMETERS["ent_reg"], initdis_method=PARAMETERS["initdis_method"],
        save_swusot=PARAMETERS["save_swusot"])
    if list(plan.index.astype(str)) != reference_ids or list(plan.columns.astype(str)) != spatial_ids:
        raise ValueError("native SWOT transport ID axes differ from the complete input axes")
    cell_by_spot = np.asarray(plan.to_numpy(), dtype=np.float64)
    if cell_by_spot.shape != (len(reference_ids), len(spatial_ids)):
        raise ValueError("native SWOT transport matrix has unexpected shape")
    if not np.isfinite(cell_by_spot).all() or (cell_by_spot < 0).any():
        raise ValueError("native SWOT transport matrix contains nonfinite or negative values")
    graph_scores = cell_by_spot.T
    rows, cols = np.nonzero(graph_scores > 0)
    scores = graph_scores[rows, cols]
    if not scores.size:
        raise ValueError("native SWOT transport matrix has no positive supported edges")

    graph = args.output_root / "score_graph"
    graph.mkdir()
    np.savez_compressed(graph/"edges.npz", row_indices=rows.astype(np.int64),
                        column_indices=cols.astype(np.int64), scores=scores.astype(np.float64))
    adapter_commit, adapter_dirty = git_identity(args.adapter_source_commit)
    packages = {name: importlib.metadata.version(name)
                for name in ("SWOT", "numpy", "pandas", "scipy", "torch", "POT")}
    adaptation = ("Transpose SWOT's native reference-cell-by-spot transport plan into "
        "spatial-by-reference orientation; omit exactly-zero values as unsupported; retain "
        "every positive native score without thresholding or renormalization; apply the "
        "separately declared SpatialMapKit fixed-capacity decoder. SWOT receives reference "
        "cell_types and spatial coordinates as native inputs.")
    write_json(graph/"manifest.json", {
        "schema_version": 1, "method_id": "SWOTscsm", "source_version": SWOT_COMMIT,
        "score_semantics": "transport", "orientation": "spatial_by_reference",
        "spatial_ids": spatial_ids, "reference_ids": reference_ids, "feature_ids": features,
        "adaptation": adaptation, "truth_input_used": False,
        "candidate_policy": "explicit_native_support",
        "environment": {"python": platform.python_version(), "packages": packages,
            "spatialmapkit_adapter_commit": adapter_commit,
            "spatialmapkit_adapter_worktree_dirty": adapter_dirty},
        "method_parameters": dict(PARAMETERS), "model_assets": {},
    })
    result = {
        "status": "completed", "method_id": "SWOTscsm", "source_version": SWOT_COMMIT,
        "adapter_commit": adapter_commit, "adapter_worktree_dirty": adapter_dirty,
        "spatial_units": len(spatial_ids), "reference_cells": len(reference_ids),
        "shared_features": len(features), "transport_shape_reference_by_spatial": list(cell_by_spot.shape),
        "positive_native_edges": int(scores.size),
        "zero_native_entries_omitted_as_unsupported": int(cell_by_spot.size-scores.size),
        "positive_score_min": float(scores.min()), "positive_score_max": float(scores.max()),
        "truth_input_used": False, "wall_seconds": float(time.perf_counter()-started),
        "process_peak_rss_bytes": (int(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss*1024)
                                   if resource is not None else None),
        "preflight": preflight, "score_graph": str(graph),
        "claim": "native SWOT scores exported for downstream fixed-capacity assignment; no biological accuracy claim",
    }
    write_json(args.output_root/"producer_result.json", result)
    print(json.dumps(result, indent=2, ensure_ascii=False))


if __name__ == "__main__":
    main()
