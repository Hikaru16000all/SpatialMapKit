"""Run the pinned Polyomino source snapshot and export its native probabilities.

This producer uses the upstream 2D Polyomino spot-mapping function on the
complete frozen reference and spatial axes. Capacity constrained unique-cell
assignment is a separate SpatialMapKit decoding step.
"""
import argparse
from importlib.metadata import version
import json
import os
import platform
from pathlib import Path
import shutil
import subprocess
import sys
import time

import anndata as ad
import numpy as np
import pandas as pd
import psutil
from scipy import sparse

POLYOMINO_COMMIT = "9c46888a720fd1a52e75c0612023cfc64320d4e5"
POLYOMINO_VERSION = "1.0.0"
OVERHEAD_BYTES = 2 * 1024**3
MAX_MEMORY_FRACTION = 0.75


def _ids(values, label):
    result = [str(value) for value in values]
    if not result or any(not value.strip() for value in result) or len(set(result)) != len(result):
        raise ValueError(f"{label} must be a nonempty unique ID axis")
    return result


def validate_paired_rna_axes(reference_ids, mapping_feature_ids, paired_ids, paired_feature_ids):
    paired_ids = _ids(paired_ids, "paired RNA IDs")
    if paired_ids != reference_ids:
        raise ValueError("paired RNA IDs must exactly match the complete reference axis")
    mapping_feature_ids = _ids(mapping_feature_ids, "mapping feature IDs")
    paired_feature_ids = _ids(paired_feature_ids, "paired RNA feature IDs")
    paired_feature_set = set(paired_feature_ids)
    missing = [feature for feature in mapping_feature_ids if feature not in paired_feature_set]
    if missing:
        raise ValueError(f"paired RNA feature axis lacks {len(missing)} frozen mapping feature IDs")
    return len(paired_feature_ids)


def estimate_working_bytes(n_spatial, n_reference, n_features, input_bytes=0):
    if min(n_spatial, n_reference, n_features) < 1:
        raise ValueError("Polyomino axes must be nonempty")
    # The native optimizer keeps a full cell-by-spot parameter/gradient pair,
    # optimizer state and a dense cell-by-feature input, plus strip matrices.
    cells_spots = n_spatial * n_reference * 4 * 6
    expression = n_reference * n_features * 4 * 3
    strips = (n_spatial + 100) * n_features * 4 * 3
    return int(cells_spots + expression + strips + input_bytes + OVERHEAD_BYTES)


def effective_memory_limit_bytes(configured_memory_gib, available_memory_bytes):
    if configured_memory_gib < 1 or available_memory_bytes < 1:
        raise ValueError("configured and available memory must be positive")
    configured_limit = int(configured_memory_gib * 1024**3)
    return min(configured_limit, int(available_memory_bytes * MAX_MEMORY_FRACTION))


def load_capacities(path, spatial_ids, spot_id_column, capacity_column):
    table = pd.read_csv(path, dtype=str)
    if spot_id_column not in table or capacity_column not in table:
        raise ValueError("capacity table lacks declared ID or capacity column")
    ids = _ids(table[spot_id_column], "capacity spot IDs")
    if set(ids) != set(spatial_ids):
        raise ValueError("capacity IDs must exactly match the frozen spatial axis")
    values = pd.to_numeric(table[capacity_column], errors="raise").to_numpy(dtype=np.float64)
    if not np.isfinite(values).all() or (values < 0).any() or not np.equal(values, np.floor(values)).all():
        raise ValueError("spot capacities must be finite nonnegative integers")
    by_id = dict(zip(ids, values.astype(np.int64)))
    result = np.asarray([by_id[key] for key in spatial_ids], dtype=np.int64)
    if not result.any():
        raise ValueError("capacity vector has no assignment slots")
    return result


def read_capacity_source(path):
    table = pd.read_csv(path, dtype=str, usecols=["capacity_source"])
    values = table["capacity_source"].dropna().astype(str).unique().tolist()
    if len(values) != 1 or not values[0].strip():
        raise ValueError("capacity table must declare one nonempty provenance source")
    return values[0]


def inspect_inputs(config, budget):
    spatial_path, reference_path = Path(config["spatial"]), Path(config["reference"])
    capacity_path, output = Path(config["capacities"]), Path(config["output"])
    paired_path = Path(config["paired_rna"])
    if (not spatial_path.is_file() or not reference_path.is_file() or not capacity_path.is_file()
            or not paired_path.is_file()):
        raise ValueError("spatial, reference, paired RNA, and capacity inputs must exist")
    if output.exists() or not output.parent.is_dir():
        raise ValueError("output must be new and its parent directory must exist")
    source = str(config["capacity_source"])
    if not source.strip():
        raise ValueError("capacity provenance must be declared")
    spatial, reference = ad.read_h5ad(spatial_path, backed="r"), ad.read_h5ad(reference_path, backed="r")
    paired = ad.read_h5ad(paired_path, backed="r")
    try:
        spatial_ids, reference_ids = _ids(spatial.obs_names, "spatial IDs"), _ids(reference.obs_names, "reference IDs")
        feature_ids = _ids(spatial.var_names, "spatial features")
        if feature_ids != _ids(reference.var_names, "reference features"):
            raise ValueError("spatial and reference feature axes must match exactly")
        paired_feature_count = validate_paired_rna_axes(
            reference_ids, feature_ids, paired.obs_names, paired.var_names)
        if "spatial" not in spatial.obsm:
            raise ValueError("spatial H5AD lacks spatial coordinates")
        coordinates = np.asarray(spatial.obsm["spatial"], dtype=np.float64)
        if coordinates.shape != (len(spatial_ids), 2) or not np.isfinite(coordinates).all():
            raise ValueError("Polyomino requires finite two-dimensional coordinates")
        rounded = np.rint(coordinates)
        if not np.allclose(coordinates, rounded, rtol=0, atol=1e-6):
            raise ValueError("Polyomino grid adapter requires integer lattice coordinates")
        if len(np.unique(rounded, axis=0)) != len(spatial_ids):
            raise ValueError("spatial lattice coordinates must be unique")
        capacities = load_capacities(capacity_path, spatial_ids,
            config["spot_id_column"], config["capacity_column"])
        if read_capacity_source(capacity_path) != source:
            raise ValueError("declared capacity source does not match the capacity table")
        if int(capacities.sum()) > len(reference_ids):
            raise ValueError("total capacity exceeds the complete reference pool")
        estimate = estimate_working_bytes(len(spatial_ids), len(reference_ids), len(feature_ids),
            spatial_path.stat().st_size + reference_path.stat().st_size)
    finally:
        spatial.file.close()
        reference.file.close()
        paired.file.close()
    available = int(psutil.virtual_memory().available)
    free = shutil.disk_usage(output.parent).free
    if estimate > int(budget.memory_gib * 1024**3) or estimate > available * 0.5:
        raise RuntimeError("Polyomino estimate exceeds memory budget or half-available-memory reserve")
    if free < int(budget.disk_gib * 1024**3):
        raise RuntimeError("insufficient disk for declared producer reserve")
    effective_limit = effective_memory_limit_bytes(budget.memory_gib, available)
    resources = {"budget": budget._asdict(), "available_memory_bytes": available,
        "effective_memory_limit_bytes": effective_limit,
        "protected_memory_reserve_bytes": available - effective_limit,
        "free_disk_bytes": free}
    return {"spatial_count": len(spatial_ids), "reference_count": len(reference_ids),
        "feature_count": len(feature_ids), "capacity_sum": int(capacities.sum()),
        "paired_rna_feature_count": paired_feature_count,
        "mapping_features_present_in_paired_rna": True,
        "capacity_source": source, "estimated_working_bytes": estimate,
        "estimate_not_measured": True, "full_reference_axis": True,
        "truth_input_used": False, **resources}


def export_score_graph(graph_dir, native_spot_by_reference, spatial_ids, reference_ids,
                       feature_ids, capacity_source, environment, parameters):
    matrix = np.asarray(native_spot_by_reference)
    if matrix.shape != (len(spatial_ids), len(reference_ids)):
        raise ValueError("native Polyomino scores must be spot × reference")
    if not np.isfinite(matrix).all() or (matrix < 0).any():
        raise ValueError("native Polyomino probabilities must be finite and nonnegative")
    rows, columns = np.nonzero(matrix > 0)
    if not len(rows) or np.any(np.bincount(columns, minlength=len(reference_ids)) == 0):
        raise ValueError("native positive support must include every reference cell")
    graph_dir = Path(graph_dir)
    graph_dir.mkdir(parents=True, exist_ok=False)
    np.savez_compressed(graph_dir / "edges.npz", row_indices=rows.astype(np.int64),
        column_indices=columns.astype(np.int64), scores=matrix[rows, columns])
    manifest = {"schema_version": 1, "method_id": "Polyomino",
        "source_version": f"Polyomino source snapshot {POLYOMINO_COMMIT}",
        "score_semantics": "probability", "orientation": "spatial_by_reference",
        "spatial_ids": list(spatial_ids), "reference_ids": list(reference_ids),
        "feature_ids": list(feature_ids), "truth_input_used": False,
        "candidate_policy": "explicit_native_support",
        "adaptation": ("Run upstream 2D Polyomino spot_mapping on the full frozen cell and spot axes; "
            "map the exact integer obsm['spatial'] lattice to required array_col/array_row fields; "
            "export every positive native cell-to-spot probability as spot-by-reference edges; "
            "apply SpatialMapKit's separate exact capacity-constrained unique-reference decoder. "
            "No method source files are modified."),
        "environment": environment,
        "method_parameters": {**parameters, "capacity_source": capacity_source,
            "reference_pool_reduction": False, "native_output_orientation": "reference_by_spot",
            "export_orientation": "spot_by_reference"}, "model_assets": {}}
    (graph_dir / "manifest.json").write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")
    return {"positive_support_edges": int(len(rows)),
        "possible_edges": int(len(spatial_ids) * len(reference_ids))}


def produce(config):
    from collections import namedtuple
    Budget = namedtuple("Budget", "memory_gib disk_gib threads timeout_seconds max_output_gib")
    budget = Budget(**config["producer_budget"])
    inspection = inspect_inputs(config, budget)
    if inspection["estimated_working_bytes"] > budget.memory_gib * 1024**3:
        raise RuntimeError("Polyomino complete-axis estimate exceeds producer memory budget")
    source_root = Path(config["polyomino_source_root"]).resolve()
    package_root = source_root / "src"
    if not (package_root / "Polyomino" / "Polyomino.py").is_file():
        raise FileNotFoundError("pinned source root must contain src/Polyomino/Polyomino.py")
    producer_commit = str(config.get("producer_commit", "")).strip()
    if not producer_commit:
        raise ValueError("frozen config must identify the committed producer source")
    sys.path.insert(0, str(package_root))
    import torch
    import scanpy as sc
    torch.set_num_threads(budget.threads)
    torch.set_num_interop_threads(1)
    spatial_source, reference_source = ad.read_h5ad(config["spatial"]), ad.read_h5ad(config["reference"])
    spatial_ids, reference_ids = _ids(spatial_source.obs_names, "spatial IDs"), _ids(reference_source.obs_names, "reference IDs")
    feature_ids = _ids(spatial_source.var_names, "spatial features")
    coordinates = np.asarray(spatial_source.obsm["spatial"], dtype=np.float64)
    spot = spatial_source.copy()
    reference = reference_source.copy()
    # Polyomino's public API calls .toarray() on reference X; preserve values and
    # axes while supplying the sparse representation expected by that API.
    if not sparse.issparse(reference.X):
        reference.X = sparse.csr_matrix(np.asarray(reference.X))
    if not sparse.issparse(spot.X):
        spot.X = sparse.csr_matrix(np.asarray(spot.X))
    spot.obs["array_col"] = np.rint(coordinates[:, 0]).astype(np.int32)
    spot.obs["array_row"] = np.rint(coordinates[:, 1]).astype(np.int32)
    spot.obs["x"] = spot.obs["array_col"]
    spot.obs["y"] = spot.obs["array_row"]
    values = reference.X.data if sparse.issparse(reference.X) else np.asarray(reference.X).ravel()
    spatial_values = spot.X.data if sparse.issparse(spot.X) else np.asarray(spot.X).ravel()
    if not np.isfinite(values).all() or (values < 0).any() or not np.isfinite(spatial_values).all() or (spatial_values < 0).any():
        raise ValueError("Polyomino count inputs must be finite and nonnegative")
    output = Path(config["output"]).resolve()
    output.mkdir(parents=True, exist_ok=False)
    from Polyomino.Polyomino import spot_mapping
    started = time.monotonic()
    native = spot_mapping(reference, spot, genes=feature_ids, device="cpu",
        num_epochs=int(config.get("num_epochs", 500)), learning_rate=float(config.get("learning_rate", 0.1)))
    native = np.asarray(native)
    native_feature_ids = _ids(reference.uns["overlap"], "Polyomino native feature IDs")
    if not set(native_feature_ids).issubset(set(feature_ids)):
        raise ValueError("Polyomino native feature selection escaped the frozen training axis")
    parameters = {"native_function": "Polyomino.spot_mapping", "num_epochs": int(config.get("num_epochs", 500)),
        "learning_rate": float(config.get("learning_rate", 0.1)), "device": "cpu",
        "input_transform": "none; frozen input values preserved",
        "native_feature_filter": "reference min_cells=1 and exact shared feature IDs",
        "native_feature_ids": native_feature_ids,
        "producer_commit": producer_commit,
        "coordinate_mapping": "obsm spatial x->array_col and y->array_row; integer lattice"}
    export = export_score_graph(output / "score_graph", native.T, spatial_ids, reference_ids,
        native_feature_ids, config["capacity_source"],
        {"python": platform.python_version(), "torch": torch.__version__, "numpy": np.__version__,
         "scanpy": version("scanpy"), "anndata": version("anndata"),
         "score_graph_schema": "SpatialMapKit v1 interchange"}, parameters)
    mapping_config = {"schema_version": 1, "task": "spot_capacity", "method": "native_score_graph",
        "spatial": str(Path(config["spatial"]).resolve()), "reference": str(Path(config["reference"]).resolve()),
        "capacity_file": str(Path(config["capacities"]).resolve()),
        "capacity_dataset_id": config["capacity_dataset_id"], "capacity_slice_id": config["capacity_slice_id"],
        "capacity_split_id": config["capacity_split_id"], "paired_modalities": {"rna": config["paired_rna"]},
        "score_graph": str((output / "score_graph").resolve()),
        "output": str((output / "mapping").resolve()), "budget": config["mapping_budget"]}
    (output / "mapping_config.json").write_text(json.dumps(mapping_config, indent=2) + "\n", encoding="utf-8")
    report = {"status": "completed", "method": "adapted Polyomino", "source_commit": POLYOMINO_COMMIT,
        "producer_commit": producer_commit,
        "source_version": POLYOMINO_VERSION, "task": "spot_capacity", **inspection,
        "truth_input_used": False, "score_graph": str((output / "score_graph").resolve()),
        "mapping_config": str((output / "mapping_config.json").resolve()), "export": export,
        "method_parameters": parameters, "method_wall_seconds": time.monotonic() - started}
    (output / "producer_report.json").write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
    return report


def _tree_rss_bytes(root):
    total = 0
    processes = [root]
    try:
        processes.extend(root.children(recursive=True))
    except psutil.Error:
        pass
    for process in processes:
        try:
            total += process.memory_info().rss
        except psutil.Error:
            continue
    return total


def _tree_cpu_seconds(root):
    total = 0.0
    processes = [root]
    try:
        processes.extend(root.children(recursive=True))
    except psutil.Error:
        pass
    for process in processes:
        try:
            usage = process.cpu_times()
            total += usage.user + usage.system
        except psutil.Error:
            continue
    return total


def _output_bytes(path):
    if not path.exists():
        return 0
    return sum(item.stat().st_size for item in path.rglob("*") if item.is_file())


def supervise(config):
    output = Path(config["output"]).resolve()
    if output.exists() or not output.parent.is_dir():
        raise ValueError("output must be new and its parent directory must exist")
    budget_data = config["producer_budget"]
    from collections import namedtuple
    Budget = namedtuple("Budget", "memory_gib disk_gib threads timeout_seconds max_output_gib")
    budget = Budget(**budget_data)
    inspection = inspect_inputs(config, budget)
    available_memory_at_start = int(psutil.virtual_memory().available)
    memory_limit = effective_memory_limit_bytes(budget.memory_gib, available_memory_at_start)
    if inspection["estimated_working_bytes"] > memory_limit:
        raise RuntimeError("Polyomino estimate exceeds the effective runtime memory limit")
    inspection["supervisor_start_available_memory_bytes"] = available_memory_at_start
    inspection["effective_memory_limit_bytes"] = memory_limit
    inspection["protected_memory_reserve_bytes"] = available_memory_at_start - memory_limit
    available_cpus = sorted(psutil.Process().cpu_affinity())
    if len(available_cpus) < budget.threads:
        raise RuntimeError("fewer available CPUs than the declared Polyomino thread budget")
    output.parent.mkdir(parents=True, exist_ok=True)
    worker_config = output.parent / (output.name + ".worker-config.json")
    log_path = output.parent / (output.name + ".worker.log")
    status_path = output.parent / (output.name + ".supervisor.json")
    worker_config.write_text(json.dumps(config, indent=2) + "\n", encoding="utf-8")
    env = os.environ.copy()
    for key in ("PYTHONHOME", "CONDA_PREFIX", "CONDA_DEFAULT_ENV", "CONDA_EXE",
                "CONDA_PYTHON_EXE", "CONDA_SHLVL"):
        env.pop(key, None)
    for key in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS",
                "NUMEXPR_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
        env[key] = str(budget.threads)
    env["PYTHONDONTWRITEBYTECODE"] = "1"
    cache_root = Path(config["cache_root"]).resolve()
    for name in ("xdg", "tmp", "matplotlib"):
        (cache_root / name).mkdir(parents=True, exist_ok=True)
    env["XDG_CACHE_HOME"] = str(cache_root / "xdg")
    env["TMPDIR"] = str(cache_root / "tmp")
    env["MPLCONFIGDIR"] = str(cache_root / "matplotlib")
    command = [sys.executable, str(Path(__file__).resolve()),
        "--worker-config", str(worker_config)]
    started = time.monotonic()
    peak_rss, cpu_seconds, reason = 0, 0.0, None
    with log_path.open("w", encoding="utf-8") as log:
        process = subprocess.Popen(command, stdout=log, stderr=subprocess.STDOUT, env=env)
    try:
        root = psutil.Process(process.pid)
        root.cpu_affinity(available_cpus[:budget.threads])
    except (psutil.Error, OSError) as exc:
        process.kill()
        process.wait()
        raise RuntimeError(f"could not enforce Polyomino CPU affinity: {exc}") from exc
    while process.poll() is None:
        peak_rss = max(peak_rss, _tree_rss_bytes(root))
        cpu_seconds = max(cpu_seconds, _tree_cpu_seconds(root))
        elapsed = time.monotonic() - started
        if elapsed > budget.timeout_seconds:
            reason = "timeout_seconds_exceeded"
        elif peak_rss > memory_limit:
            reason = "memory_budget_exceeded"
        elif _output_bytes(output) > int(budget.max_output_gib * 1024**3):
            reason = "max_output_budget_exceeded"
        if reason:
            try:
                root.terminate()
            except psutil.Error:
                pass
            try:
                process.wait(timeout=30)
            except subprocess.TimeoutExpired:
                try:
                    root.kill()
                except psutil.Error:
                    process.kill()
                process.wait()
            break
        time.sleep(0.5)
    peak_rss = max(peak_rss, _tree_rss_bytes(root))
    cpu_seconds = max(cpu_seconds, _tree_cpu_seconds(root))
    return_code = process.wait()
    record = {"worker_exit_code": return_code, "sampled_peak_process_tree_rss_bytes": int(peak_rss),
        "sample_interval_seconds": 0.5, "wall_seconds": time.monotonic() - started,
        "process_tree_cpu_seconds": cpu_seconds, "termination_reason": reason,
        "worker_log": str(log_path), "output_bytes": _output_bytes(output),
        "effective_memory_limit_bytes": memory_limit,
        "protected_memory_reserve_bytes": inspection["protected_memory_reserve_bytes"],
        "cpu_affinity": available_cpus[:budget.threads], "cpu_affinity_status": "enforced",
        "preflight": inspection}
    status_path.write_text(json.dumps(record, indent=2) + "\n", encoding="utf-8")
    report_path = output / "producer_report.json"
    if report_path.is_file():
        report = json.loads(report_path.read_text(encoding="utf-8"))
        report["supervisor"] = record
        report_path.write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
    if reason or return_code != 0 or not report_path.is_file():
        failure = {"status": "failed", "reason": reason or "worker_nonzero_exit",
            "worker_exit_code": return_code, "log": str(log_path), "supervisor": record}
        output.with_name(output.name + ".failure.json").write_text(
            json.dumps(failure, indent=2) + "\n", encoding="utf-8")
        raise RuntimeError(reason or f"Polyomino producer exited with code {return_code}")
    return json.loads(report_path.read_text(encoding="utf-8"))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--config", type=Path)
    parser.add_argument("--preflight-only", action="store_true")
    parser.add_argument("--worker-config", type=Path, help=argparse.SUPPRESS)
    args = parser.parse_args()
    if args.config is None and args.worker_config is None:
        parser.error("--config is required")
    if args.config is not None and args.worker_config is not None:
        parser.error("--config and internal --worker-config cannot be combined")
    config = json.loads((args.worker_config or args.config).read_text(encoding="utf-8"))
    from collections import namedtuple
    Budget = namedtuple("Budget", "memory_gib disk_gib threads timeout_seconds max_output_gib")
    budget = Budget(**config["producer_budget"])
    if args.worker_config:
        produce(config)
        return
    result = inspect_inputs(config, budget)
    if args.preflight_only:
        print(json.dumps(result, ensure_ascii=False, indent=2))
        return
    print(json.dumps(supervise(config), ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
