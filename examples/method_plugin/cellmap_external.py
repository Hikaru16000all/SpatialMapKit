# SPDX-License-Identifier: GPL-3.0-or-later
"""Run the pinned CellMap workflow with frozen source-backed spot capacities.

The adapter preserves CellMap's marker, RF, transfer-anchor, cosine and linear
assignment stages. It bounds parallel work, supplies registered capacities,
rejects cluster infeasibility, and exports native cosine support for the
separate SpatialMapKit decoder. Evaluator truth is never read by this producer.
"""
import argparse
import gzip
import json
from importlib.metadata import version
import os
import platform
from pathlib import Path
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
import psutil
from scipy import sparse
from scipy.io import mmwrite
from spatialmapkit import __version__ as spatialmapkit_version
from spatialmapkit.capacity import load_capacity_csv
from spatialmapkit.data import matrix_storage
from spatialmapkit.errors import ResourceLimit
from spatialmapkit.resources import Budget, preflight
from spatialmapkit.score_io import write_score_graph
from spatialmapkit.workflow import write_json


CELLMAP_TAG = "v1.1.0"
CELLMAP_COMMIT = "748480cabad08d8f2b16741b07ed1fbf7c9862a4"
MAX_THREADS = 8
MAX_TIMEOUT_SECONDS = 86_400
FIXED_PIPELINE_OVERHEAD = 128 * 1024**3


def _ids(values, label):
    result = [str(value) for value in values]
    if not result or any(not value.strip() for value in result) or len(set(result)) != len(result):
        raise ValueError(f"{label} must be a nonempty unique ID axis")
    return result


def _runtime_environment(config):
    env = os.environ.copy()
    env.update({"OMP_NUM_THREADS": "1", "OPENBLAS_NUM_THREADS": "1",
        "MKL_NUM_THREADS": "1", "VECLIB_MAXIMUM_THREADS": "1",
        "NUMEXPR_NUM_THREADS": "1"})
    for variable, setting in {
        "R_LIBS_USER": "r_library_user", "R_LIBS_SITE": "r_library_site",
        "LD_LIBRARY_PATH": "r_library_path", "LD_PRELOAD": "r_preload", "TMPDIR": "tmp_dir",
    }.items():
        if config.get(setting):
            env[variable] = str(config[setting])
    return env


def inspect_runtime(config):
    packages = ("CellMap", "Seurat", "dplyr", "ggplot2", "Matrix", "clue", "jsonlite",
                "magrittr", "randomForest", "future", "future.apply", "irlba", "tidyr")
    vector = ",".join(f'"{name}"' for name in packages)
    expression = (f"p<-c({vector}); missing<-p[!vapply(p,requireNamespace,logical(1),quietly=TRUE)]; "
        "if(length(missing)) stop(paste('missing R packages:',paste(missing,collapse=','))); "
        "cat(paste('R_VERSION',as.character(getRversion()),sep='='),'\\n',sep=''); "
        "for(x in p) cat(paste(x,as.character(packageVersion(x)),sep='='),'\\n',sep='')")
    try:
        result = subprocess.run([str(Path(config["rscript"]).resolve()), "-e", expression],
            check=True, capture_output=True, text=True, timeout=180, env=_runtime_environment(config))
    except (OSError, subprocess.SubprocessError) as exc:
        detail = getattr(exc, "stderr", None) or str(exc)
        raise ValueError(f"CellMap R runtime dependency check failed: {detail}") from exc
    versions = {}
    for line in result.stdout.splitlines():
        if "=" in line:
            key, value = line.strip().split("=", 1)
            versions[key] = value
    if versions.get("R_VERSION") != "4.3.3" or any(name not in versions for name in packages):
        raise ValueError("CellMap runtime must load every required package under the project R 4.3.3 runtime")
    return versions


def estimate_working_bytes(spatial_storage_bytes, reference_storage_bytes,
                           n_spatial, n_reference, total_capacity):
    """Bound Seurat workspace, full distance matrix, and expanded LSAP copies."""
    pairwise_distance = int(n_spatial) * int(n_reference) * 8
    expanded_assignment = int(total_capacity) * int(n_reference) * 16
    return int(FIXED_PIPELINE_OVERHEAD + 10 * (spatial_storage_bytes + reference_storage_bytes)
               + pairwise_distance + expanded_assignment)


def validate_native_assignments(assignments, spatial_ids, reference_ids, capacities):
    """Check CellMap's capacity-aware native allocation against complete frozen axes."""
    required = {"spot_id", "reference_id"}
    if not required.issubset(assignments.columns):
        raise ValueError("CellMap native assignment output lacks spot/reference IDs")
    if assignments["spot_id"].isna().any() or assignments["reference_id"].isna().any():
        raise ValueError("CellMap native assignment output contains missing IDs")
    if not set(assignments["spot_id"].astype(str)).issubset(set(spatial_ids)):
        raise ValueError("CellMap assigned a spot outside the frozen spatial axis")
    assigned_references = assignments["reference_id"].astype(str).tolist()
    if not set(assigned_references).issubset(set(reference_ids)) or len(set(assigned_references)) != len(assigned_references):
        raise ValueError("CellMap native assignment output must use unique IDs from the complete reference axis")
    actual = assignments["spot_id"].astype(str).value_counts().reindex(spatial_ids, fill_value=0).to_numpy()
    if not np.array_equal(actual, np.asarray(capacities, dtype=np.int64)):
        raise ValueError("CellMap native assignment output does not exactly fill registered spot capacities")
    return {"assigned_cells": len(assignments), "unique_reference_cells": len(set(assigned_references)),
            "exact_capacity_match": True}


def inspect_inputs(config):
    spatial_path = Path(config["spatial"]).resolve()
    reference_path = Path(config["reference"]).resolve()
    paired_path = Path(config["paired_rna"]).resolve()
    capacity_path = Path(config["capacity_file"]).resolve()
    output = Path(config["output"]).resolve()
    budget = Budget(**config["producer_budget"])
    if budget.threads > MAX_THREADS or budget.timeout_seconds > MAX_TIMEOUT_SECONDS:
        raise ValueError("CellMap producer is limited to eight threads and 24 hours")
    if (not all(path.is_file() for path in (spatial_path, reference_path, paired_path, capacity_path))
            or output.exists() or not output.parent.is_dir()):
        raise ValueError("all frozen inputs must exist and output must be new under an existing parent")
    runtime_paths = (Path(config["bridge"]), Path(config["rscript"]),
                     Path(config["r_library_site"]))
    if not all(path.exists() for path in runtime_paths):
        raise ValueError("CellMap bridge, Rscript, and project-owned R site library must exist")
    if not Path(config["tmp_dir"]).parent.is_dir():
        raise ValueError("CellMap temporary directory parent must exist")
    runtime = inspect_runtime(config)

    spatial_storage = matrix_storage(str(spatial_path))
    reference_storage = matrix_storage(str(reference_path))
    spatial = ad.read_h5ad(spatial_path, backed="r")
    reference = ad.read_h5ad(reference_path, backed="r")
    paired = ad.read_h5ad(paired_path, backed="r")
    try:
        spatial_ids = _ids(spatial.obs_names, "spatial IDs")
        reference_ids = _ids(reference.obs_names, "reference IDs")
        paired_ids = _ids(paired.obs_names, "paired reference IDs")
        features = _ids(spatial.var_names, "mapping features")
        paired_features = _ids(paired.var_names, "paired RNA features")
        if features != _ids(reference.var_names, "reference features"):
            raise ValueError("frozen spatial and reference feature axes must match exactly")
        if set(features) - set(paired_features):
            raise ValueError("paired reference RNA lacks frozen mapping features")
        if paired_ids != reference_ids:
            raise ValueError("paired RNA IDs must exactly match the full frozen reference order")
        if "CellType" not in paired.obs:
            raise ValueError("paired reference source must contain the frozen CellType annotation")
        labels = paired.obs["CellType"].astype("string")
        if labels.isna().any() or labels.str.strip().eq("").any():
            raise ValueError("CellType labels must be complete for every reference cell")
        counts = paired.obs["CellType"].value_counts(dropna=False)
        if int(counts.min()) < 50:
            raise ValueError("CellMap's frozen min.sc.cell=50 filter would reduce the full reference pool")
        if "spatial" not in spatial.obsm:
            raise ValueError("spatial H5AD must contain the frozen two-dimensional spatial coordinate axis")
        coordinates = np.asarray(spatial.obsm["spatial"], dtype=np.float64)
        if coordinates.shape != (len(spatial_ids), 2) or not np.isfinite(coordinates).all():
            raise ValueError("spatial coordinates must be finite and exactly match the spatial axis")
        capacities, provenance = load_capacity_csv(capacity_path, spatial_path,
            dataset_id=config["capacity_dataset_id"], slice_id=config["capacity_slice_id"],
            split_id=config["capacity_split_id"])
        capacities = np.asarray(capacities, dtype=np.int64)
        if int(capacities.sum()) < 1 or int(capacities.sum()) > len(reference_ids):
            raise ValueError("registered capacities must be positive in total and fit the complete reference pool")
        estimate = estimate_working_bytes(spatial_storage["working_bytes"],
            reference_storage["working_bytes"], len(spatial_ids), len(reference_ids), int(capacities.sum()))
        resources = preflight(estimate, budget, output.parent)
        return {"spatial_ids": spatial_ids, "reference_ids": reference_ids,
            "features": features, "capacities": capacities.tolist(), "capacity_provenance": provenance,
            "n_spatial": len(spatial_ids), "n_reference": len(reference_ids),
            "n_features": len(features), "capacity_sum": int(capacities.sum()),
            "cell_type_count": int(counts.size), "cell_type_minimum": int(counts.min()),
            "paired_rna_feature_count": len(paired_features),
            "r_runtime": runtime,
            "estimated_working_bytes": estimate, "estimate_not_measured": True,
            "full_reference_axis": True, "truth_input_used": False, **resources}
    finally:
        spatial.file.close()
        reference.file.close()
        paired.file.close()


def _write_lines(path, values):
    with Path(path).open("w", encoding="utf-8", newline="") as stream:
        for value in values:
            stream.write(str(value) + "\n")


def _write_matrix_market(path, matrix):
    value = matrix.tocsr() if sparse.issparse(matrix) else sparse.csr_matrix(np.asarray(matrix))
    if not np.isfinite(value.data).all() or (value.data < 0).any():
        raise ValueError("CellMap mapping matrices must contain finite nonnegative values")
    with gzip.open(path, "wb", compresslevel=1) as stream:
        mmwrite(stream, value, field="real")


def _compact_inspection(inspection):
    return {key: value for key, value in inspection.items()
            if key not in {"spatial_ids", "reference_ids", "features", "capacities"}}


def _write_inputs(config, destination, inspection):
    destination = Path(destination)
    destination.mkdir(parents=True, exist_ok=False)
    spatial = ad.read_h5ad(config["spatial"])
    reference = ad.read_h5ad(config["reference"])
    paired = ad.read_h5ad(config["paired_rna"], backed="r")
    try:
        spatial_ids, reference_ids = inspection["spatial_ids"], inspection["reference_ids"]
        features = inspection["features"]
        if list(map(str, spatial.obs_names)) != spatial_ids or list(map(str, reference.obs_names)) != reference_ids:
            raise ValueError("H5AD observation order changed after the full-path preflight")
        if list(map(str, spatial.var_names)) != features or list(map(str, reference.var_names)) != features:
            raise ValueError("H5AD feature order changed after the full-path preflight")
        for name, data, ids in (("spatial", spatial, spatial_ids),
                                 ("reference", reference, reference_ids)):
            _write_matrix_market(destination / f"{name}.mtx.gz", data.X)
        coords = np.asarray(spatial.obsm["spatial"], dtype=np.float64)
        pd.DataFrame(coords, index=spatial_ids, columns=["x", "y"]).to_csv(
            destination / "coordinates.tsv", sep="\t", index_label="spot_id")
        pd.DataFrame({"capacity": inspection["capacities"]}, index=spatial_ids).to_csv(
            destination / "capacities.tsv", sep="\t", index_label="spot_id")
        labels = paired.obs["CellType"].astype(str).to_numpy()
        if len(labels) != len(reference_ids):
            raise ValueError("paired reference CellType axis changed after preflight")
        pd.DataFrame({"CellType": labels}, index=reference_ids).to_csv(
            destination / "cell_types.tsv", sep="\t", index_label="cell_id")
        _write_lines(destination / "spatial_ids.tsv", spatial_ids)
        _write_lines(destination / "reference_ids.tsv", reference_ids)
        _write_lines(destination / "features.tsv", features)
    finally:
        paired.file.close()


def _export_scores(score_path, graph_path, inspection, config, bridge_result):
    spatial_ids, reference_ids = inspection["spatial_ids"], inspection["reference_ids"]
    spatial_index = {value: index for index, value in enumerate(spatial_ids)}
    reference_index = {value: index for index, value in enumerate(reference_ids)}
    row_parts, column_parts, score_parts = [], [], []
    edge_count = 0
    for chunk in pd.read_csv(score_path, sep="\t", header=None,
                             names=["spot_id", "reference_id", "score"], chunksize=1_000_000):
        rows = chunk["spot_id"].map(spatial_index)
        columns = chunk["reference_id"].map(reference_index)
        scores = pd.to_numeric(chunk["score"], errors="raise").to_numpy(dtype=np.float64)
        if rows.isna().any() or columns.isna().any() or not np.isfinite(scores).all():
            raise ValueError("CellMap score output contains unknown IDs or nonfinite scores")
        row_parts.append(rows.to_numpy(dtype=np.int64))
        column_parts.append(columns.to_numpy(dtype=np.int64))
        score_parts.append(scores)
        edge_count += len(chunk)
    if not edge_count:
        raise ValueError("CellMap returned no supported cosine scores")
    rows = np.concatenate(row_parts)
    columns = np.concatenate(column_parts)
    scores = np.concatenate(score_parts)
    edge_keys = rows.astype(np.uint64) * np.uint64(len(reference_ids)) + columns.astype(np.uint64)
    if np.unique(edge_keys).size != edge_count:
        raise ValueError("CellMap score graph contains duplicate spot-reference edges")
    del edge_keys
    write_score_graph(graph_path, row_indices=rows, column_indices=columns, scores=scores,
        spatial_ids=spatial_ids, reference_ids=reference_ids, method_id="CellMap",
        source_version=f"CellMap {CELLMAP_TAG} ({CELLMAP_COMMIT}; DESCRIPTION package version 1.0.0)",
        score_semantics="similarity",
        adaptation=("Use the pinned CellMap marker, RF, transfer-anchor and cosine stages on the complete frozen axes; "
            "normalize the source RNA assay and precompute documented spatial clusters required by the high-resolution workflow; "
            "supply source-registered spot capacities to the native linear-assignment objective; explicitly "
            "cap parallel helpers; use the Hungarian solver for square and rectangular feasible groups and "
            "fail when cluster capacities exceed distinct predicted candidates. SpatialMapKit separately "
            "decodes the exported native cosine support under the same exact capacities. Synthetic within-spot "
            "coordinates are not generated or treated as observed."),
        environment={**bridge_result["environment"], "Python": platform.python_version(),
            "numpy": np.__version__, "anndata": version("anndata"),
            "spatialmapkit": spatialmapkit_version},
        method_parameters={"capacity_source": inspection["capacity_provenance"]["capacity_source"],
            "capacity_sum": inspection["capacity_sum"], "n_workers": config["producer_budget"]["threads"],
            "marker_features": bridge_result["marker_features"],
            "native_candidate_policy": "RF predicted spatial-cluster membership",
            "assignment_objective": "maximum CellMap cosine similarity under exact integer capacities"},
        feature_ids=inspection["features"])
    return {"supported_edges": edge_count, "possible_edges": len(spatial_ids) * len(reference_ids),
            "score_minimum": float(scores.min()), "score_maximum": float(scores.max())}


def _build_mapping_config(config, score_graph):
    mapping_budget = config["mapping_budget"]
    Budget(**mapping_budget)
    return {"schema_version": 1, "task": "spot_capacity", "method": "native_score_graph",
        "spatial": str(Path(config["spatial"]).resolve()),
        "reference": str(Path(config["reference"]).resolve()),
        "capacity_file": str(Path(config["capacity_file"]).resolve()),
        "capacity_dataset_id": config["capacity_dataset_id"],
        "capacity_slice_id": config["capacity_slice_id"],
        "capacity_split_id": config["capacity_split_id"],
        "paired_modalities": {"rna": str(Path(config["paired_rna"]).resolve())},
        "score_graph": str(Path(score_graph).resolve()),
        "output": str((Path(config["output"]).resolve() / "mapping").resolve()),
        "budget": mapping_budget}


def produce(config):
    output = Path(config["output"]).resolve()
    inspection = inspect_inputs(config)
    output.mkdir(parents=True, exist_ok=False)
    Path(config["tmp_dir"]).mkdir(parents=True, exist_ok=True)
    upstream = output / "upstream"
    upstream.mkdir()
    input_dir = upstream / "inputs"
    bridge_output = upstream / "bridge"
    _write_inputs(config, input_dir, inspection)
    bridge = Path(config["bridge"]).resolve()
    rscript = Path(config["rscript"]).resolve()
    if not bridge.is_file() or not rscript.is_file():
        raise FileNotFoundError("CellMap bridge and Rscript executable must exist")
    env = _runtime_environment(config)
    subprocess.run([str(rscript), str(bridge), str(input_dir), str(bridge_output),
                    str(config["producer_budget"]["threads"])],
        check=True, timeout=config["producer_budget"]["timeout_seconds"], env=env)
    bridge_result = json.loads((bridge_output / "bridge_result.json").read_text(encoding="utf-8"))
    native = pd.read_csv(bridge_output / "native_assignments.tsv", sep="\t", dtype=str)
    assignment_audit = validate_native_assignments(native, inspection["spatial_ids"],
        inspection["reference_ids"], inspection["capacities"])
    if len(native) != inspection["capacity_sum"]:
        raise ValueError("CellMap native allocation count differs from the registered total capacity")
    graph = output / "score_graph"
    score_summary = _export_scores(bridge_output / "scores.tsv.gz", graph,
                                   inspection, config, bridge_result)
    mapping_config = _build_mapping_config(config, graph)
    write_json(output / "mapping_config.json", mapping_config)
    report = {"status": "completed", "method_id": "CellMap", "source_tag": CELLMAP_TAG,
        "source_commit": CELLMAP_COMMIT, "spatial_units": inspection["n_spatial"],
        "reference_cells": inspection["n_reference"], "mapping_features": inspection["n_features"],
        "capacity_sum": inspection["capacity_sum"], "capacity_source": inspection["capacity_provenance"]["capacity_source"],
        "truth_input_used": False, "preflight": _compact_inspection(inspection), "bridge": bridge_result,
        "native_assignment_audit": assignment_audit,
        "mapping_config": str(output / "mapping_config.json"), **score_summary}
    write_json(output / "producer_report.json", report)
    return report


def _attach_supervisor(path, record):
    report = json.loads(Path(path).read_text(encoding="utf-8"))
    report["supervisor"] = record
    write_json(path, report)


def supervise(config):
    output = Path(config["output"]).resolve()
    if output.exists() or not output.parent.is_dir():
        raise ValueError("output must be new and its parent must exist")
    inspection = inspect_inputs(config)
    available_memory = int(psutil.virtual_memory().available)
    effective_limit = min(int(config["producer_budget"]["memory_gib"] * 1024**3),
                          available_memory // 2)
    if inspection["estimated_working_bytes"] > effective_limit:
        raise ResourceLimit("CellMap estimate exceeds the budget after reserving half of available memory")
    budget = Budget(**config["producer_budget"])
    parent_process = psutil.Process()
    available_cpus = sorted(parent_process.cpu_affinity())
    if len(available_cpus) < budget.threads:
        raise ResourceLimit("fewer CPUs are available than the declared CellMap thread budget")
    affinity = available_cpus[:budget.threads]
    worker_config = output.with_name(output.name + ".worker.json")
    log_path = output.with_name(output.name + ".worker.log")
    status_path = output.with_name(output.name + ".supervisor.json")
    write_json(worker_config, config)
    command = [sys.executable, str(Path(__file__).resolve()), "--worker-config", str(worker_config)]
    env = os.environ.copy()
    for key in ("CONDA_PREFIX", "CONDA_DEFAULT_ENV", "CONDA_EXE", "CONDA_SHLVL", "PYTHONHOME"):
        env.pop(key, None)
    with log_path.open("x", encoding="utf-8") as log:
        process = subprocess.Popen(command, stdout=log, stderr=subprocess.STDOUT, env=env)
    root = psutil.Process(process.pid)
    root.cpu_affinity(affinity)
    if sorted(root.cpu_affinity()) != affinity:
        root.kill()
        process.wait()
        raise ResourceLimit("CellMap worker CPU affinity could not be enforced")
    started, peak, reason = time.monotonic(), 0, None
    while process.poll() is None:
        try:
            tree = [root] + root.children(recursive=True)
        except psutil.NoSuchProcess:
            tree = []
        rss = 0
        for child in tree:
            try:
                rss += child.memory_info().rss
            except (psutil.NoSuchProcess, psutil.AccessDenied):
                pass
        peak = max(peak, rss)
        elapsed = time.monotonic() - started
        output_bytes = sum(path.stat().st_size for path in output.rglob("*") if path.is_file()) if output.exists() else 0
        if rss > effective_limit:
            reason = "process-tree RSS exceeded effective memory limit"
        elif elapsed > budget.timeout_seconds:
            reason = "wall time exceeded declared timeout"
        elif output_bytes > budget.max_output_gib * 1024**3:
            reason = "producer output exceeded declared limit"
        elif shutil.disk_usage(output.parent).free < budget.disk_gib * 1024**3:
            reason = "free disk fell below declared reserve"
        if reason:
            for child in reversed(tree):
                try:
                    child.kill()
                except (psutil.NoSuchProcess, psutil.AccessDenied, OSError):
                    pass
            process.wait()
            break
        time.sleep(1)
    record = {"worker_exit_code": process.returncode, "sampled_peak_tree_rss_bytes": peak,
        "wall_seconds": time.monotonic() - started, "termination_reason": reason,
        "worker_log": str(log_path), "cpu_affinity": affinity, "cpu_affinity_status": "enforced",
        "effective_memory_limit_bytes": effective_limit,
        "protected_memory_reserve_bytes": available_memory - effective_limit}
    write_json(status_path, record)
    report_path = output / "producer_report.json"
    if report_path.is_file():
        _attach_supervisor(report_path, record)
    if reason or process.returncode != 0 or not report_path.is_file():
        failure = {"status": "failed", "reason": reason or "worker_nonzero_exit_or_missing_report",
            "worker_exit_code": process.returncode, "preflight": _compact_inspection(inspection),
            "supervisor": record, "log": str(log_path)}
        write_json(output.with_name(output.name + ".failure.json"), failure)
        raise RuntimeError(failure["reason"])
    return json.loads(report_path.read_text(encoding="utf-8"))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--config", type=Path)
    parser.add_argument("--worker-config", type=Path, help=argparse.SUPPRESS)
    parser.add_argument("--preflight-only", action="store_true")
    args = parser.parse_args()
    if args.worker_config:
        produce(json.loads(args.worker_config.read_text(encoding="utf-8")))
        return
    if args.config is None:
        parser.error("--config is required")
    config = json.loads(args.config.read_text(encoding="utf-8"))
    result = _compact_inspection(inspect_inputs(config)) if args.preflight_only else supervise(config)
    print(json.dumps(result, indent=2, ensure_ascii=False))


if __name__ == "__main__":
    main()
