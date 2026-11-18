"""Run pinned DistMap on frozen H5AD axes and export every native score.

This external method plugin reads only the truth-free spatial and reference
mapping inputs. DistMap chooses its binarization thresholds from the query
expression and exports an exponentiated MCC score for every pair. The project
then applies its separate exact one-to-one decoder.
"""
import argparse
from importlib.metadata import version
import json
import os
from pathlib import Path
import platform
import shutil
import subprocess
import sys
import time

import anndata as ad
import numpy as np
import pandas as pd
import psutil
from scipy import sparse

from spatialmapkit.data import matrix_storage, read_matrix
from spatialmapkit.resources import Budget, preflight
from spatialmapkit.score_io import write_score_graph
from spatialmapkit.workflow import write_json


DISTMAP_COMMIT = "d416f5dcce051a588347fb4ab48c4dbbfa9fe9c5"
QUANTILES = [0.15, 0.16]
REFERENCE_SCALE_FACTOR = 10_000
OVERHEAD_BYTES = 1 * 1024**3


def _ids(values, label):
    result = [str(value) for value in values]
    if not result or any(not value.strip() for value in result) or len(set(result)) != len(result):
        raise ValueError(f"{label} must be a nonempty unique ID axis")
    return result


def inspect_inputs(spatial_path, reference_path, paired_rna_path, output_root, budget):
    spatial_path, reference_path = map(lambda value: Path(value).resolve(),
                                       (spatial_path, reference_path))
    paired_rna_path, output_root = Path(paired_rna_path).resolve(), Path(output_root).resolve()
    if (not spatial_path.is_file() or not reference_path.is_file() or not paired_rna_path.is_file()
            or output_root.exists() or not output_root.parent.is_dir()):
        raise ValueError("all H5AD inputs must exist and output must be new under an existing directory")
    spatial_info, reference_info = matrix_storage(str(spatial_path)), matrix_storage(str(reference_path))
    estimate = (4 * (spatial_info["working_bytes"] + reference_info["working_bytes"])
        + 3 * spatial_info["shape"][0] * reference_info["shape"][0] * 8
        + 3 * spatial_info["shape"][0] * reference_info["shape"][0] * 16
        + OVERHEAD_BYTES)
    resources = preflight(estimate, budget, output_root.parent)
    spatial = ad.read_h5ad(spatial_path, backed="r")
    reference = ad.read_h5ad(reference_path, backed="r")
    paired = ad.read_h5ad(paired_rna_path, backed="r")
    try:
        spatial_ids = _ids(spatial.obs_names, "spatial IDs")
        reference_ids = _ids(reference.obs_names, "reference IDs")
        paired_ids = _ids(paired.obs_names, "paired RNA IDs")
        features = _ids(spatial.var_names, "mapping features")
        if features != [str(value) for value in reference.var_names]:
            raise ValueError("spatial and reference mapping feature axes must match exactly in order")
        if paired_ids != reference_ids:
            raise ValueError("paired RNA reference IDs must exactly match the full mapping reference order")
        if len(features) < 3:
            raise ValueError("DistMap requires at least three frozen mapping features")
        return {"spatial_ids": spatial_ids, "reference_ids": reference_ids,
            "features": features, "n_spatial": len(spatial_ids),
            "n_reference": len(reference_ids), "n_features": len(features),
            "estimated_working_bytes": int(estimate), "estimate_not_measured": True,
            "truth_input_used": False, **resources}
    finally:
        spatial.file.close()
        reference.file.close()
        paired.file.close()


def _dense_values(data):
    value = data.X.toarray() if sparse.issparse(data.X) else np.asarray(data.X)
    value = np.asarray(value, dtype=np.float64)
    if not np.isfinite(value).all() or (value < 0).any():
        raise ValueError("DistMap inputs must contain finite nonnegative observed values")
    return value


def prepare_distmap_inputs(spatial, reference, *, scale_factor=REFERENCE_SCALE_FACTOR,
                           excluded_features=None):
    """Prepare the binary in-situ atlas and normalized reference on mapping genes only."""
    spatial_values = _dense_values(spatial)
    reference_counts = _dense_values(reference)
    if not np.equal(reference_counts, np.rint(reference_counts)).all():
        raise ValueError("DistMap reference input must contain raw integer-valued counts")
    spatial_binary = (spatial_values > 0).astype(np.float64)
    features = np.asarray(reference.var_names, dtype=str)
    constant_query = np.ptp(spatial_binary, axis=0) == 0
    if excluded_features is None:
        excluded = []
    else:
        excluded = [str(value) for value in excluded_features]
        if len(set(excluded)) != len(excluded) or any(not value.strip() for value in excluded):
            raise ValueError("excluded_features must contain unique nonempty feature IDs")
        expected_excluded = [str(value) for value in features if value in set(excluded)]
        if len(expected_excluded) != len(excluded):
            raise ValueError("excluded_features contains IDs outside the frozen mapping feature axis")
        excluded = expected_excluded
    keep = ~np.isin(features, excluded)
    if keep.sum() < 3:
        raise ValueError("DistMap requires at least three features after explicit exclusions")
    reference_used = reference_counts[:, keep]
    library_sizes = reference_used.sum(axis=1)
    if not np.isfinite(library_sizes).all() or (library_sizes <= 0).any():
        raise ValueError("DistMap reference mapping-feature library sizes must be finite and positive")
    reference_normalized = np.log1p(reference_counts * (scale_factor / library_sizes[:, None]))
    if not np.isfinite(reference_normalized).all():
        raise ValueError("DistMap normalized reference values must be finite")
    thresholdable_reference = np.asarray([
        np.ptp(column[column > 0]) > 0 if np.any(column > 0) else False
        for column in reference_normalized.T
    ])
    incompatible = features[constant_query | ~thresholdable_reference]
    if list(incompatible) != excluded:
        raise ValueError(
            "DistMap adaptive correlation thresholding requires variable spatial detections "
            "and at least two distinct positive reference values per mapping feature; "
            f"incompatible features: {incompatible.tolist()}; explicit exclusions: {excluded}"
        )
    return (spatial_binary[:, keep], reference_used, reference_normalized[:, keep],
        features[keep].tolist(), excluded)


def _run_r(rscript, bridge, r_library, tmp_dir, upstream_dir, spatial_values,
           reference_counts, reference_normalized, spatial_ids, reference_ids, features, *, preload, lib_path,
           memory_gib, timeout_seconds):
    query_path = upstream_dir / "query_binary.csv"
    reference_raw_path = upstream_dir / "reference_raw_counts.csv"
    reference_normalized_path = upstream_dir / "reference_normalized.csv"
    score_path, metadata_path = upstream_dir / "native_scores.bin", upstream_dir / "r_metadata.txt"
    pd.DataFrame(spatial_values, index=spatial_ids, columns=features).to_csv(query_path)
    pd.DataFrame(reference_counts, index=reference_ids, columns=features).to_csv(reference_raw_path)
    pd.DataFrame(reference_normalized, index=reference_ids, columns=features).to_csv(reference_normalized_path)
    env = os.environ.copy()
    env.update({"R_LIBS_USER": str(r_library), "TMPDIR": str(tmp_dir),
        "OMP_NUM_THREADS": "1", "OPENBLAS_NUM_THREADS": "1", "MKL_NUM_THREADS": "1"})
    if preload:
        env["LD_PRELOAD"] = str(preload)
    if lib_path:
        env["LD_LIBRARY_PATH"] = str(lib_path) + os.pathsep + env.get("LD_LIBRARY_PATH", "")
    command = [str(rscript), "--vanilla", str(bridge), str(query_path),
        str(reference_raw_path), str(reference_normalized_path), str(score_path), str(metadata_path)]
    process = subprocess.Popen(command, env=env)
    root = psutil.Process(os.getpid())
    peak = root.memory_info().rss
    started = time.monotonic()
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
        if rss > memory_gib * 1024**3 or time.monotonic() - started > timeout_seconds:
            for child in reversed(root.children(recursive=True)):
                try:
                    child.kill()
                except (psutil.NoSuchProcess, OSError):
                    pass
            try:
                process.kill()
            except OSError:
                pass
            process.wait()
            raise RuntimeError("DistMap producer exceeded its declared memory or wall-time budget")
        time.sleep(0.2)
    if process.returncode != 0:
        raise RuntimeError(f"pinned DistMap R producer exited with code {process.returncode}")
    metadata = metadata_path.read_text(encoding="utf-8").splitlines()
    if len(metadata) != 2 or not score_path.is_file():
        raise RuntimeError("DistMap R producer did not return a score matrix and R/package versions")
    expected_bytes = len(spatial_ids) * len(reference_ids) * 8
    if score_path.stat().st_size != expected_bytes:
        raise RuntimeError("DistMap native score file does not match the complete query/reference axes")
    return {"r_version": metadata[0], "distmap_version": metadata[1],
        "sampled_peak_process_tree_rss_bytes": int(peak),
        "r_producer_wall_seconds": time.monotonic() - started,
        "r_score_storage_order": "R column-major; query rows by reference columns"}, score_path


def export_native_scores(score_path, graph, spatial_ids, reference_ids, features, runtime,
                         excluded_features=None):
    score_count = len(spatial_ids) * len(reference_ids)
    if Path(score_path).stat().st_size != score_count * 8:
        raise ValueError("DistMap native score file does not match the complete query/reference axes")
    scores = np.memmap(score_path, dtype="<f8", mode="r", shape=(score_count,))
    minimum, maximum = np.inf, -np.inf
    for start in range(0, score_count, 2_000_000):
        block = np.asarray(scores[start:start + 2_000_000])
        if not np.isfinite(block).all() or (block <= 0).any():
            raise ValueError("DistMap exponentiated MCC scores must be finite and positive on complete support")
        minimum, maximum = min(minimum, float(block.min())), max(maximum, float(block.max()))
    rows = np.tile(np.arange(len(spatial_ids), dtype=np.int32), len(reference_ids))
    columns = np.repeat(np.arange(len(reference_ids), dtype=np.int32), len(spatial_ids))
    write_score_graph(graph, row_indices=rows, column_indices=columns, scores=scores,
        spatial_ids=spatial_ids, reference_ids=reference_ids, method_id="distmap",
        source_version=f"DistMap 0.1.1 at {DISTMAP_COMMIT}", score_semantics="similarity",
        adaptation=("Run the pinned native DistMap query-adaptive binarization and exponentiated MCC scoring; "
            "binarize spatial in-situ measurements as detected when the frozen mapping-feature value is >0; "
            "normalize raw reference counts by each cell's total over mapping-only features, scale to 10,000 "
            "and apply natural log1p; restore reference IDs to the upstream score columns in the unchanged input order because "
            "mapCells does not name those columns; retain every dense query-reference score including "
            "MCC-zero pairs at score 1; apply SpatialMapKit's separate exact one-to-one decoder; "
            f"predeclared input exclusions: {list(excluded_features or [])}."),
        environment={"python": platform.python_version(), "R": runtime["r_version"],
            "DistMap": runtime["distmap_version"], "numpy": np.__version__,
            "anndata": version("anndata"), "spatialmapkit": version("spatialmapkit")},
        method_parameters={"quantiles": QUANTILES, "feature_ids": features,
            "spatial_binarization": "mapping-feature measurement > 0",
            "reference_normalization": "log1p(raw_count / mapping-feature library size * 10000)",
            "normalization_feature_scope": "retained frozen mapping-only features after declared exclusions; evaluator-only features excluded",
            "predeclared_excluded_feature_ids": list(excluded_features or []),
            "support": "all query-reference pairs, including exponentiated MCC-zero pairs",
            "query_adaptive_threshold_selection": True}, model_assets={}, feature_ids=features)
    return {"native_supported_edges": score_count, "native_score_minimum": minimum,
        "native_score_maximum": maximum, "score_semantics": "similarity",
        "support": "complete query-reference matrix"}


def _attach_supervisor_record(result_path, record):
    result_path = Path(result_path)
    result = json.loads(result_path.read_text(encoding="utf-8"))
    result["supervisor"] = record
    with result_path.open("w", encoding="utf-8") as stream:
        json.dump(result, stream, ensure_ascii=False, indent=2, allow_nan=False)
        stream.write("\n")
    return result


def _build_mapping_config(config, graph, output):
    task = config.get("task", "cell_unique")
    mapping_config = {"schema_version": 1, "task": task,
        "method": "native_score_graph", "spatial": str(Path(config["spatial"]).resolve()),
        "reference": str(Path(config["reference"]).resolve()),
        "paired_modalities": {"rna": str(Path(config["paired_rna"]).resolve())},
        "score_graph": str(Path(graph).resolve()),
        "output": str((Path(output) / "mapping").resolve()), "budget": config["mapping_budget"]}
    if task == "spot_capacity":
        required = ("capacity_file", "capacity_dataset_id", "capacity_slice_id", "capacity_split_id")
        if any(not config.get(key) for key in required):
            raise ValueError("spot_capacity requires capacity_file and complete capacity selectors")
        capacity_file = Path(config["capacity_file"]).resolve()
        if not capacity_file.is_file():
            raise ValueError("spot_capacity capacity_file must exist")
        mapping_config.update({"capacity_file": str(capacity_file),
            "capacity_dataset_id": config["capacity_dataset_id"],
            "capacity_slice_id": config["capacity_slice_id"],
            "capacity_split_id": config["capacity_split_id"]})
    elif task != "cell_unique":
        raise ValueError("task must be cell_unique or spot_capacity")
    return mapping_config


def produce(config):
    output = Path(config["output_root"]).resolve()
    preflight_report = inspect_inputs(config["spatial"], config["reference"],
        config["paired_rna"], output, Budget(**config["producer_budget"]))
    spatial, reference = read_matrix(config["spatial"]), read_matrix(config["reference"])
    try:
        spatial_ids = _ids(spatial.obs_names, "spatial IDs")
        reference_ids = _ids(reference.obs_names, "reference IDs")
        features = _ids(spatial.var_names, "mapping features")
        spatial_values, reference_values, reference_normalized, features_used, excluded = prepare_distmap_inputs(
            spatial, reference, excluded_features=config.get("excluded_features"))
    finally:
        spatial.file.close()
        reference.file.close()
    output.mkdir(parents=True)
    upstream = output / "upstream"
    upstream.mkdir()
    started = time.perf_counter()
    runtime, score_path = _run_r(Path(config["rscript"]), Path(config["bridge"]),
        Path(config["r_library"]), Path(config["tmp_dir"]), upstream,
        spatial_values, reference_values, reference_normalized, spatial_ids, reference_ids, features_used,
        preload=config.get("preload_libstdcxx"), lib_path=config.get("library_path"),
        memory_gib=config["producer_budget"]["memory_gib"],
        timeout_seconds=config["producer_budget"]["timeout_seconds"])
    graph = output / "score_graph"
    score_summary = export_native_scores(score_path, graph, spatial_ids, reference_ids,
        features_used, runtime, excluded_features=excluded)
    mapping_config_path = output / "mapping_config.json"
    mapping_budget = config["mapping_budget"]
    mapping_config = _build_mapping_config({**config, "mapping_budget": mapping_budget}, graph, output)
    write_json(mapping_config_path, mapping_config)
    result = {"status": "completed", "method_id": "distmap", "source_version": DISTMAP_COMMIT,
        "spatial_units": len(spatial_ids), "reference_cells": len(reference_ids),
        "mapping_features": len(features_used), "excluded_features": excluded, **score_summary,
        "truth_input_used": False, "preflight": preflight_report, "runtime": runtime,
        "mapping_config": str(mapping_config_path), "wall_seconds": time.perf_counter() - started,
        "claim": "complete native DistMap score graph exported; exact assignment and biological evaluation are separate"}
    write_json(output / "producer_result.json", result)
    return result


def _supervise(config):
    output = Path(config["output_root"]).resolve()
    if output.exists() or not output.parent.is_dir():
        raise ValueError("output must be new and its parent must exist")
    _build_mapping_config(config, output / "score_graph", output)
    inspection = inspect_inputs(config["spatial"], config["reference"], config["paired_rna"],
        output, Budget(**config["producer_budget"]))
    snapshot = output.with_name(output.name + ".submitted.json")
    log_path = output.with_name(output.name + ".worker.log")
    status_path = output.with_name(output.name + ".supervisor.json")
    worker_config = output.with_name(output.name + ".worker-config.json")
    write_json(snapshot, {"operation": "distmap_external_producer", "config": config,
        "preflight": inspection})
    write_json(worker_config, config)
    env = os.environ.copy()
    env.update({"OMP_NUM_THREADS": "1", "OPENBLAS_NUM_THREADS": "1",
        "MKL_NUM_THREADS": "1", "PYTHONDONTWRITEBYTECODE": "1"})
    start_time, peak = time.monotonic(), 0
    with log_path.open("x", encoding="utf-8") as log:
        process = subprocess.Popen([sys.executable, str(Path(__file__).resolve()),
            "--worker-config", str(worker_config)], stdout=log, stderr=subprocess.STDOUT, env=env)
    root = psutil.Process(process.pid)
    affinity = None
    if hasattr(root, "cpu_affinity"):
        try:
            available = root.cpu_affinity()
            affinity = available[:1] if available else None
            if affinity:
                root.cpu_affinity(affinity)
        except (psutil.NoSuchProcess, psutil.AccessDenied, OSError):
            affinity = None
    budget = Budget(**config["producer_budget"])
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
        output_bytes = sum(p.stat().st_size for p in output.rglob("*") if p.is_file()) if output.exists() else 0
        if rss > budget.memory_gib * 1024**3:
            reason = "process-tree RSS exceeded declared memory budget"
        elif elapsed > budget.timeout_seconds:
            reason = "wall time exceeded declared timeout"
        elif output_bytes > budget.max_output_gib * 1024**3:
            reason = "producer outputs exceeded declared output budget"
        elif output.exists() and shutil.disk_usage(output.parent).free < budget.disk_gib * 1024**3:
            reason = "free disk fell below declared reserve"
        if reason:
            for child in reversed(root.children(recursive=True)):
                try:
                    child.kill()
                except (psutil.NoSuchProcess, OSError):
                    pass
            try:
                root.kill()
            except (psutil.NoSuchProcess, OSError):
                pass
            process.wait()
            break
        time.sleep(0.2)
    output_bytes = sum(p.stat().st_size for p in output.rglob("*") if p.is_file()) if output.exists() else 0
    record = {"worker_exit_code": process.returncode, "sampled_peak_tree_rss_bytes": peak,
        "sample_interval_seconds": 0.2, "wall_seconds": time.monotonic() - start_time,
        "termination_reason": reason, "worker_log": str(log_path), "output_bytes": output_bytes,
        "cpu_affinity": affinity, "cpu_affinity_status": "enforced" if affinity else "unavailable"}
    write_json(status_path, record)
    if reason or process.returncode != 0:
        failure = {"status": "failed", "reason": reason or "worker_nonzero_exit",
            "worker_exit_code": process.returncode, "log": str(log_path),
            "preflight": inspection}
        write_json(output.with_name(output.name + ".failure.json"), failure)
    if output.is_dir() and (output / "producer_result.json").is_file():
        result_path = output / "producer_result.json"
        _attach_supervisor_record(result_path, record)
    if reason or process.returncode != 0:
        raise RuntimeError(reason or f"DistMap producer worker exited with code {process.returncode}")
    return json.loads((output / "producer_result.json").read_text(encoding="utf-8"))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--spatial", type=Path)
    parser.add_argument("--reference", type=Path)
    parser.add_argument("--paired-rna", type=Path)
    parser.add_argument("--output-root", type=Path)
    parser.add_argument("--rscript", type=Path)
    parser.add_argument("--r-library", type=Path)
    parser.add_argument("--tmp-dir", type=Path)
    parser.add_argument("--preload-libstdcxx", type=Path)
    parser.add_argument("--library-path", type=Path)
    parser.add_argument("--memory-gib", type=float, default=32)
    parser.add_argument("--disk-gib", type=float, default=8)
    parser.add_argument("--timeout-seconds", type=int, default=86400)
    parser.add_argument("--max-output-gib", type=float, default=8)
    parser.add_argument("--task", choices=("cell_unique", "spot_capacity"), default="cell_unique")
    parser.add_argument("--capacity-file", type=Path)
    parser.add_argument("--capacity-dataset-id")
    parser.add_argument("--capacity-slice-id")
    parser.add_argument("--capacity-split-id")
    parser.add_argument("--excluded-features-json", type=Path)
    parser.add_argument("--worker-config", type=Path, help=argparse.SUPPRESS)
    args = parser.parse_args()
    if args.worker_config:
        produce(json.loads(args.worker_config.read_text(encoding="utf-8")))
        return
    required = (args.spatial, args.reference, args.paired_rna, args.output_root,
                args.rscript, args.r_library, args.tmp_dir)
    if any(value is None for value in required):
        parser.error("spatial, reference, paired-rna, output-root, rscript, r-library and tmp-dir are required")
    producer_budget = Budget(memory_gib=args.memory_gib, disk_gib=args.disk_gib,
        threads=1, timeout_seconds=args.timeout_seconds, max_output_gib=args.max_output_gib)
    mapping_budget = {"memory_gib": args.memory_gib, "disk_gib": args.disk_gib,
        "threads": 1, "timeout_seconds": args.timeout_seconds,
        "max_output_gib": args.max_output_gib}
    excluded_features = None
    if args.excluded_features_json:
        if not args.excluded_features_json.is_file():
            parser.error("excluded-features-json must name an existing JSON file")
        excluded_features = json.loads(args.excluded_features_json.read_text(encoding="utf-8"))
        if not isinstance(excluded_features, list) or any(not isinstance(item, str) for item in excluded_features):
            parser.error("excluded-features-json must contain a JSON array of feature IDs")
    if args.task == "spot_capacity" and any(value is None for value in
        (args.capacity_file, args.capacity_dataset_id, args.capacity_slice_id, args.capacity_split_id)):
        parser.error("spot_capacity requires --capacity-file and all three --capacity-*-id selectors")
    config = {"task": args.task, "capacity_file": str(args.capacity_file.resolve()) if args.capacity_file else None,
        "capacity_dataset_id": args.capacity_dataset_id,
        "capacity_slice_id": args.capacity_slice_id, "capacity_split_id": args.capacity_split_id,
        "excluded_features": excluded_features,
        "spatial": str(args.spatial.resolve()), "reference": str(args.reference.resolve()),
        "paired_rna": str(args.paired_rna.resolve()), "output_root": str(args.output_root.resolve()),
        "rscript": str(args.rscript.resolve()), "bridge": str(Path(__file__).with_name("distmap_producer.R").resolve()),
        "r_library": str(args.r_library.resolve()), "tmp_dir": str(args.tmp_dir.resolve()),
        "preload_libstdcxx": str(args.preload_libstdcxx.resolve()) if args.preload_libstdcxx else None,
        "library_path": str(args.library_path.resolve()) if args.library_path else None,
        "producer_budget": {"memory_gib": producer_budget.memory_gib,
            "disk_gib": producer_budget.disk_gib, "threads": producer_budget.threads,
            "timeout_seconds": producer_budget.timeout_seconds,
            "max_output_gib": producer_budget.max_output_gib}, "mapping_budget": mapping_budget}
    result = _supervise(config)
    print(json.dumps(result, indent=2, ensure_ascii=False))


if __name__ == "__main__":
    main()
