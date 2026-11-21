"""Run pinned Celloc regular mapping and export its native transport.

This project adapter uses the pinned vendored Celloc snapshot's native
``task="mapping"`` with the full reference-cell axis and source-backed
per-spot capacities. Its native transport is transposed to the SpatialMapKit
spot-by-reference score-graph contract; the project's exact decoder and the
snapshot's existing CPU/kNN fallback changes are disclosed adaptations. No
evaluator truth is read by this producer.

The upstream reference-cell spatial graph requires ``X_pca``. This adapter
computes that representation from the normalized frozen matching-feature
matrix, so the reference graph does not depend on held-out or ancillary source
features.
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

PROJECT_SRC = Path(__file__).resolve().parents[2] / "src"
if str(PROJECT_SRC) not in sys.path:
    sys.path.insert(0, str(PROJECT_SRC))

import anndata as ad
import numpy as np
import pandas as pd
import psutil
from scipy import sparse
from spatialmapkit import __version__ as spatialmapkit_version
from spatialmapkit.data import matrix_storage
from spatialmapkit.errors import ResourceLimit
from spatialmapkit.matching import validate_capacity_source
from spatialmapkit.resources import Budget, preflight
from spatialmapkit.score_io import write_score_graph
from spatialmapkit.workflow import write_json


CELLOC_SOURCE_COMMIT = "933a678ac08bf9ac6b630a0b29152a8e3c882689"
CELLOC_PACKAGE_SNAPSHOT_COMMIT = "ade7290fa7ebb4b83a1bdf5134e3f829305fd658"
CELLOC_UPSTREAM_COMMIT = "d0f2e06ffc9783f785c769a1be8ae9fe1fa346ef"
CELLOC_TASK = "mapping"
NORMALIZATION_TARGET = 1_000_000
PAIRWISE_REFERENCE_COPIES = 5
OVERHEAD_BYTES = 2 * 1024**3
MAX_MEMORY_FRACTION = 0.75


def effective_memory_limit_bytes(configured_memory_gib, available_memory_bytes):
    if configured_memory_gib <= 0 or available_memory_bytes <= 0:
        raise ValueError("configured and available memory must be positive")
    configured_limit = int(configured_memory_gib * 1024**3)
    return min(configured_limit, int(available_memory_bytes * MAX_MEMORY_FRACTION))


def _ids(values, label):
    result = [str(value) for value in values]
    if not result or any(not value.strip() for value in result) or len(set(result)) != len(result):
        raise ValueError(f"{label} must be a nonempty unique ID axis")
    return result


def validate_paired_rna_axes(reference_ids, mapping_feature_ids, paired_ids, paired_feature_ids):
    paired_ids = _ids(paired_ids, "paired RNA IDs")
    if paired_ids != reference_ids:
        raise ValueError("paired RNA IDs must exactly match the full mapping reference order")
    mapping_feature_ids = _ids(mapping_feature_ids, "mapping feature IDs")
    paired_feature_ids = _ids(paired_feature_ids, "paired RNA feature IDs")
    paired_feature_set = set(paired_feature_ids)
    missing = [feature for feature in mapping_feature_ids if feature not in paired_feature_set]
    if missing:
        raise ValueError(f"paired RNA feature axis lacks {len(missing)} frozen mapping feature IDs")
    return len(paired_feature_ids)


def load_capacities(path, spatial_ids, *, spot_id_column, capacity_column):
    table = pd.read_csv(path, dtype=str)
    if spot_id_column not in table or capacity_column not in table:
        raise ValueError("capacity table is missing the declared spot-ID or capacity column")
    ids = _ids(table[spot_id_column], "capacity spot IDs")
    if set(ids) != set(spatial_ids):
        raise ValueError("capacity spot IDs must exactly match the complete frozen spatial axis")
    values = pd.to_numeric(table[capacity_column], errors="raise").to_numpy(dtype=np.float64)
    if (not np.isfinite(values).all() or (values < 0).any()
            or not np.equal(values, np.floor(values)).all()):
        raise ValueError("spot capacities must be finite nonnegative integers")
    by_id = dict(zip(ids, values.astype(np.int64)))
    result = np.asarray([by_id[spot_id] for spot_id in spatial_ids], dtype=np.int64)
    if not result.any():
        raise ValueError("the capacity vector must contain at least one assignment slot")
    return result


def read_capacity_source(path, source_column="capacity_source"):
    table = pd.read_csv(path, dtype=str, usecols=[source_column])
    sources = table[source_column].dropna().astype(str).unique().tolist()
    if len(sources) != 1 or not sources[0].strip():
        raise ValueError("capacity table must declare exactly one nonempty provenance source")
    return sources[0]


def resolve_config_input_paths(config, config_path):
    """Resolve optional input paths against a portable config's input root."""
    resolved = dict(config)
    input_root_value = resolved.get("input_root")
    if input_root_value is None:
        return resolved
    input_root = Path(input_root_value).expanduser()
    if not input_root.is_absolute():
        input_root = Path(config_path).resolve().parent / input_root
    input_root = input_root.resolve()
    for key in ("spatial", "reference", "capacities", "paired_rna"):
        value = Path(resolved[key]).expanduser()
        resolved[key] = str((value if value.is_absolute() else input_root / value).resolve())
    return resolved


def estimate_working_bytes(n_spatial, n_reference, n_features,
                           spatial_storage_bytes=0, reference_storage_bytes=0):
    """Conservative source-operation peak estimate; this is not measured RSS."""
    n_spatial, n_reference, n_features = map(int, (n_spatial, n_reference, n_features))
    if min(n_spatial, n_reference, n_features) < 1:
        raise ValueError("Celloc axes must be nonempty")
    pairwise = n_reference * n_reference * 8
    score = n_reference * n_spatial * 8
    dense_expression = (n_spatial + n_reference) * n_features * 8
    return int(
        PAIRWISE_REFERENCE_COPIES * pairwise
        + 4 * score
        + 3 * dense_expression
        + spatial_storage_bytes + reference_storage_bytes
        + OVERHEAD_BYTES
    )


def inspect_inputs(spatial_path, reference_path, capacity_path, output_dir, budget,
                   *, spot_id_column, capacity_column, capacity_source, paired_rna_path=None):
    spatial_path, reference_path, capacity_path = [
        Path(value).resolve() for value in (spatial_path, reference_path, capacity_path)]
    paired_rna_path = Path(paired_rna_path).resolve() if paired_rna_path else None
    output_dir = Path(output_dir).resolve()
    if (not spatial_path.is_file() or not reference_path.is_file() or not capacity_path.is_file()
            or (paired_rna_path is not None and not paired_rna_path.is_file())
            or output_dir.exists() or not output_dir.parent.is_dir()):
        raise ValueError("all mapping inputs must exist and output must be new under an existing directory")
    if not str(capacity_source).strip():
        raise ValueError("capacity provenance must be declared")
    validate_capacity_source(capacity_source)
    spatial_info = matrix_storage(str(spatial_path))
    reference_info = matrix_storage(str(reference_path))
    spatial = ad.read_h5ad(spatial_path, backed="r")
    reference = ad.read_h5ad(reference_path, backed="r")
    paired = ad.read_h5ad(paired_rna_path, backed="r") if paired_rna_path else None
    try:
        spatial_ids = _ids(spatial.obs_names, "spatial IDs")
        reference_ids = _ids(reference.obs_names, "reference IDs")
        spatial_features = _ids(spatial.var_names, "spatial feature IDs")
        reference_features = _ids(reference.var_names, "reference feature IDs")
        if spatial_features != reference_features:
            raise ValueError("spatial and reference mapping feature axes must match exactly in order")
        paired_feature_count = (validate_paired_rna_axes(reference_ids, reference_features,
            paired.obs_names, paired.var_names) if paired is not None else None)
        if "spatial" not in spatial.obsm:
            raise ValueError("spatial H5AD lacks its registered coordinate axis")
        coordinates = np.asarray(spatial.obsm["spatial"], dtype=np.float64)
        if coordinates.shape != (len(spatial_ids), 2) or not np.isfinite(coordinates).all():
            raise ValueError("spatial coordinates must be finite n_spatial × 2")
        if not np.any(coordinates != coordinates[0]):
            raise ValueError("Celloc spatial-distance normalization requires nonidentical spot coordinates")
        table_capacity_source = read_capacity_source(capacity_path)
        if table_capacity_source != capacity_source:
            raise ValueError("declared capacity source does not match capacity table provenance")
        capacities = load_capacities(capacity_path, spatial_ids,
            spot_id_column=spot_id_column, capacity_column=capacity_column)
        if int(capacities.sum()) > len(reference_ids):
            raise ValueError("total spot capacity exceeds the complete reference-cell pool")
        estimate = estimate_working_bytes(len(spatial_ids), len(reference_ids),
            len(spatial_features), spatial_info["working_bytes"], reference_info["working_bytes"])
    finally:
        spatial.file.close()
        reference.file.close()
        if paired is not None:
            paired.file.close()
    resources = preflight(estimate, budget, output_dir.parent)
    available_memory = int(resources["available_memory_bytes"])
    effective_limit = effective_memory_limit_bytes(budget.memory_gib, available_memory)
    if estimate > effective_limit:
        raise ResourceLimit("Celloc estimate exceeds the effective memory limit after reserving 25% of available memory")
    return {
        "spatial_count": len(spatial_ids), "reference_count": len(reference_ids),
        "feature_count": len(spatial_features), "capacity_sum": int(capacities.sum()),
        "capacity_source": str(capacity_source), "estimated_working_bytes": estimate,
        "estimate_not_measured": True, "full_reference_axis": True,
        "paired_rna_axis_checked": paired_rna_path is not None,
        "paired_rna_feature_count": paired_feature_count,
        "mapping_features_present_in_paired_rna": paired_feature_count is not None,
        "truth_input_used": False, **resources,
        "effective_memory_limit_bytes": effective_limit,
        "protected_memory_reserve_bytes": available_memory - effective_limit,
    }


def _load_celloc(source_root):
    source_root = Path(source_root).resolve()
    package = source_root / "Celloc"
    if not (package / "CELLOC.py").is_file():
        raise FileNotFoundError("Celloc source root must contain Celloc/CELLOC.py")
    if str(source_root) not in sys.path:
        sys.path.insert(0, str(source_root))
    import importlib
    import types
    if "Celloc" not in sys.modules:
        package_module = types.ModuleType("Celloc")
        package_module.__path__ = [str(package)]
        package_module.__package__ = "Celloc"
        sys.modules["Celloc"] = package_module
    for name in ("Celloc.utils", "Celloc.loss", "Celloc.mapping_optimizer", "Celloc.CELLOC"):
        if name not in sys.modules:
            submodule = name.rsplit(".", 1)[1]
            spec = importlib.util.spec_from_file_location(name, package / f"{submodule}.py")
            if spec is None or spec.loader is None:
                raise ImportError(f"cannot load pinned Celloc module {submodule}")
            module = importlib.util.module_from_spec(spec)
            module.__package__ = "Celloc"
            sys.modules[name] = module
            spec.loader.exec_module(module)
    celloc = importlib.import_module("Celloc.CELLOC")
    original_knn_graph = celloc.knn_graph
    original_nearest_neighbors = celloc.NearestNeighbors
    celloc._spatial_graph_backend = None

    def observed_knn_graph(*args, **kwargs):
        result = original_knn_graph(*args, **kwargs)
        celloc._spatial_graph_backend = "torch_geometric_knn_graph"
        return result

    class ObservedNearestNeighbors(original_nearest_neighbors):
        def fit(self, *args, **kwargs):
            celloc._spatial_graph_backend = "scikit_learn_nearest_neighbors"
            return super().fit(*args, **kwargs)

    celloc.knn_graph = observed_knn_graph
    celloc.NearestNeighbors = ObservedNearestNeighbors
    return celloc


def _dense_nonnegative(data, label):
    values = data.X.toarray() if sparse.issparse(data.X) else np.asarray(data.X)
    values = np.asarray(values, dtype=np.float64)
    if not np.isfinite(values).all() or (values < 0).any():
        raise ValueError(f"{label} mapping values must be finite and nonnegative")
    return values


def export_score_graph(graph_dir, native_reference_by_spot, spatial_ids, reference_ids,
                       feature_ids, *, capacity_source, environment, parameters):
    native = np.asarray(native_reference_by_spot)
    if native.shape != (len(reference_ids), len(spatial_ids)):
        raise ValueError("Celloc native transport must have reference × spatial dimensions")
    if not np.isfinite(native).all() or (native < 0).any():
        raise ValueError("Celloc native transport must be finite and nonnegative")
    row_sums = native.sum(axis=1, dtype=np.float64)
    if not np.allclose(row_sums, 1.0, rtol=1e-5, atol=1e-6):
        raise ValueError("Celloc mapping transport rows must retain native unit-sum softmax semantics")
    spot_by_reference = native.T
    rows, columns = np.nonzero(spot_by_reference > 0)
    if len(rows) == 0:
        raise ValueError("Celloc native transport has no positive support")
    if np.any(np.bincount(columns, minlength=len(reference_ids)) == 0):
        raise ValueError("Celloc native support omits at least one reference candidate")
    write_score_graph(graph_dir, row_indices=rows, column_indices=columns,
        scores=spot_by_reference[rows, columns], spatial_ids=spatial_ids,
        reference_ids=reference_ids, method_id="Celloc",
        source_version=(f"Celloc vendor snapshot {CELLOC_SOURCE_COMMIT}; package/license snapshot "
            f"{CELLOC_PACKAGE_SNAPSHOT_COMMIT}; upstream source {CELLOC_UPSTREAM_COMMIT}"),
        score_semantics="probability",
        adaptation=("Run native Celloc paired_align(task='mapping') on the full frozen reference-cell axis and all spots, "
            "with source-backed per-spot capacities supplied as b_init; transpose the native reference-by-spot "
            "softmax transport to the project spot-by-reference graph; retain every positive native edge; "
            "apply SpatialMapKit's separate exact capacity-constrained unique-reference decoder. "
            "Compute the required reference-cell X_pca with Scanpy from normalized matching features only "
            "(100 components, zero-centered Arpack, random_state=2024); no held-out features enter that graph. "
            "This is adapted Celloc: the vendored source snapshot also contains the previously disclosed "
            "CPU-device and sklearn-kNN fallback changes; this adapter adds the reference PCA, graph transpose, "
            "and decoder."),
        environment=environment,
        method_parameters={**parameters, "capacity_source": str(capacity_source),
            "native_score_orientation": "reference_by_spot", "export_orientation": "spot_by_reference",
            "native_task": CELLOC_TASK, "reference_pool_reduction": False},
        feature_ids=feature_ids)
    return {"positive_support_edges": int(len(rows)),
        "possible_edges": int(len(spatial_ids) * len(reference_ids)),
        "native_transport_row_sum_min": float(row_sums.min()),
        "native_transport_row_sum_max": float(row_sums.max())}


def build_mapping_config(config, score_graph):
    required = ("capacity_dataset_id", "capacity_slice_id", "capacity_split_id", "paired_rna")
    if any(not config.get(key) for key in required):
        raise ValueError("mapping config requires frozen capacity selectors and paired RNA source")
    paired_rna = Path(config["paired_rna"]).resolve()
    capacity_file = Path(config["capacities"]).resolve()
    if not paired_rna.is_file():
        raise ValueError("paired RNA source must exist for the separately audited transfer")
    mapping_budget = config.get("mapping_budget", {
        "memory_gib": 64, "disk_gib": 24, "threads": 4,
        "timeout_seconds": 172_800, "max_output_gib": 24})
    Budget(**mapping_budget)
    return {
        "schema_version": 1,
        "task": "spot_capacity",
        "method": "native_score_graph",
        "spatial": str(Path(config["spatial"]).resolve()),
        "reference": str(Path(config["reference"]).resolve()),
        "capacity_file": str(capacity_file),
        "capacity_dataset_id": config["capacity_dataset_id"],
        "capacity_slice_id": config["capacity_slice_id"],
        "capacity_split_id": config["capacity_split_id"],
        "paired_modalities": {"rna": str(paired_rna)},
        "score_graph": str(Path(score_graph).resolve()),
        "output": str((Path(config["output"]).resolve() / "mapping").resolve()),
        "budget": mapping_budget,
    }


def produce(config):
    spatial_path = Path(config["spatial"]).resolve()
    reference_path = Path(config["reference"]).resolve()
    capacity_path = Path(config["capacities"]).resolve()
    output = Path(config["output"]).resolve()
    budget_data = config["producer_budget"]
    max_bytes = int(float(budget_data["memory_gib"]) * 1024**3)
    budget = Budget(**budget_data)
    inspection = inspect_inputs(spatial_path, reference_path, capacity_path, output, budget,
        spot_id_column=config["spot_id_column"], capacity_column=config["capacity_column"],
        capacity_source=config["capacity_source"], paired_rna_path=config["paired_rna"])
    if inspection["estimated_working_bytes"] > max_bytes:
        raise ResourceLimit("Celloc complete-reference estimate exceeds the declared memory budget")

    celloc = _load_celloc(config["celloc_source_root"])
    import torch
    torch.set_num_threads(budget.threads)
    torch.set_num_interop_threads(1)
    import scanpy as sc
    spatial_source = ad.read_h5ad(spatial_path)
    reference_source = ad.read_h5ad(reference_path)
    spatial_ids = _ids(spatial_source.obs_names, "spatial IDs")
    reference_ids = _ids(reference_source.obs_names, "reference IDs")
    feature_ids = _ids(spatial_source.var_names, "spatial feature IDs")
    if feature_ids != _ids(reference_source.var_names, "reference feature IDs"):
        raise ValueError("mapping feature axes changed after preflight")
    capacities = load_capacities(capacity_path, spatial_ids,
        spot_id_column=config["spot_id_column"], capacity_column=config["capacity_column"])
    coordinates = np.asarray(spatial_source.obsm["spatial"], dtype=np.float64)
    spatial_values = _dense_nonnegative(spatial_source, "spatial")
    reference_values = _dense_nonnegative(reference_source, "reference")
    # Pass only matrix axes and coordinates to Celloc; annotations and other obs
    # fields are intentionally excluded from method inputs.
    spatial = ad.AnnData(spatial_values,
        obs=pd.DataFrame(index=spatial_ids),
        var=pd.DataFrame(index=feature_ids), obsm={"spatial": coordinates})
    reference = ad.AnnData(reference_values,
        obs=pd.DataFrame(index=reference_ids), var=pd.DataFrame(index=feature_ids))
    sc.pp.normalize_total(spatial, target_sum=NORMALIZATION_TARGET)
    sc.pp.log1p(spatial)
    sc.pp.normalize_total(reference, target_sum=NORMALIZATION_TARGET)
    sc.pp.log1p(reference)
    if not np.isfinite(spatial.X).all() or not np.isfinite(reference.X).all():
        raise ValueError("Celloc normalized mapping values must remain finite")
    if np.any(np.std(reference.X, axis=1) == 0):
        raise ValueError("Celloc PCC reference dissimilarity requires nonconstant reference profiles")
    if min(reference.shape) <= 100:
        raise ValueError("Celloc reference PCA requires more than 100 cells and mapping features")
    sc.pp.pca(reference, n_comps=100, zero_center=True, use_highly_variable=False,
        svd_solver="arpack", random_state=2024)
    if reference.obsm["X_pca"].shape != (reference.n_obs, 100):
        raise ValueError("Celloc reference PCA did not produce the frozen 100-component embedding")
    if not np.isfinite(reference.obsm["X_pca"]).all():
        raise ValueError("Celloc reference PCA contains nonfinite values")
    output.mkdir(parents=True, exist_ok=False)

    parameters = {"task": CELLOC_TASK, "b_init": "source-backed integer capacities",
        "sc_dissimilarity": "pcc", "sp_dissimilarity": "kl", "use_rep": False,
        "alpha": 0, "lambda_rate": 0.1, "num_epochs": 500,
        "learning_rate": 0.001, "random_state": 2024,
        "normalization": "normalize_total(1e6), log1p", "threads": budget.threads,
        "reference_graph_embedding": "Scanpy PCA, 100 components, zero-centered Arpack, seed 2024, all frozen matching features",
        "full_reference_axis": True}
    started = time.monotonic()
    native = celloc.paired_align(reference, spatial, b_init=capacities,
        use_gpu=False, task=CELLOC_TASK)
    native = np.asarray(native)
    if celloc._spatial_graph_backend is None:
        raise RuntimeError("Celloc completed without recording its spatial kNN graph backend")
    export = export_score_graph(output / "score_graph", native, spatial_ids,
        reference_ids, feature_ids, capacity_source=config["capacity_source"],
        environment={"python": platform.python_version(), "torch": version("torch"),
            "numpy": np.__version__, "scanpy": version("scanpy"),
            "anndata": version("anndata"), "torch_geometric": version("torch-geometric"),
            "spatialmapkit": spatialmapkit_version,
            "celloc_spatial_graph_backend": celloc._spatial_graph_backend}, parameters=parameters)
    mapping_config = build_mapping_config(config, output / "score_graph")
    mapping_config_path = output / "mapping_config.json"
    write_json(mapping_config_path, mapping_config)
    report = {"status": "completed", "method": "adapted Celloc",
        "source_commit": CELLOC_SOURCE_COMMIT,
        "package_license_snapshot_commit": CELLOC_PACKAGE_SNAPSHOT_COMMIT,
        "upstream_source_commit": CELLOC_UPSTREAM_COMMIT,
        "task": CELLOC_TASK, "spatial_count": len(spatial_ids),
        "reference_count": len(reference_ids), "feature_count": len(feature_ids),
        "capacity_sum": int(capacities.sum()), "capacity_source": config["capacity_source"],
        "truth_input_used": False, "full_reference_axis": True,
        "preflight": inspection, "score_graph": str((output / "score_graph").resolve()),
        "mapping_config": str(mapping_config_path.resolve()),
        "export": export, "method_parameters": parameters,
        "method_wall_seconds": time.monotonic() - started}
    write_json(output / "producer_report.json", report)
    return report


def _attach_supervisor_record(report_path, record):
    report_path = Path(report_path)
    report = json.loads(report_path.read_text(encoding="utf-8"))
    report["supervisor"] = record
    temporary_path = report_path.with_name(f".{report_path.name}.{os.getpid()}.tmp")
    try:
        with temporary_path.open("x", encoding="utf-8") as stream:
            json.dump(report, stream, ensure_ascii=False, indent=2, allow_nan=False)
            stream.write("\n")
        os.replace(temporary_path, report_path)
    finally:
        temporary_path.unlink(missing_ok=True)
    return report


def supervise(config):
    output = Path(config["output"]).resolve()
    budget_data = config["producer_budget"]
    budget = Budget(**budget_data)
    inspection = inspect_inputs(config["spatial"], config["reference"], config["capacities"],
        output, budget, spot_id_column=config["spot_id_column"],
        capacity_column=config["capacity_column"], capacity_source=config["capacity_source"],
        paired_rna_path=config["paired_rna"])
    available_memory_at_start = int(psutil.virtual_memory().available)
    memory_limit = effective_memory_limit_bytes(budget.memory_gib, available_memory_at_start)
    if inspection["estimated_working_bytes"] > memory_limit:
        raise ResourceLimit("Celloc estimate exceeds the effective memory limit after reserving 25% of available memory")
    inspection["supervisor_start_available_memory_bytes"] = available_memory_at_start
    inspection["effective_memory_limit_bytes"] = memory_limit
    inspection["protected_memory_reserve_bytes"] = available_memory_at_start - memory_limit
    available = sorted(psutil.Process().cpu_affinity())
    if len(available) < budget.threads:
        raise ResourceLimit("fewer CPUs are available than the declared Celloc thread budget")
    affinity = available[:budget.threads]
    output.parent.mkdir(parents=True, exist_ok=True)
    worker_config = output.parent / (output.name + ".worker-config.json")
    log_path = output.parent / (output.name + ".worker.log")
    status_path = output.parent / (output.name + ".supervisor.json")
    write_json(worker_config, config)
    env = os.environ.copy()
    for key in ("PYTHONPATH", "PYTHONHOME", "CONDA_PREFIX", "CONDA_DEFAULT_ENV",
                "CONDA_EXE", "CONDA_PYTHON_EXE", "CONDA_SHLVL"):
        env.pop(key, None)
    for key in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS",
                "NUMEXPR_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
        env[key] = str(budget.threads)
    env["PYTHONDONTWRITEBYTECODE"] = "1"
    env["PYTHONUNBUFFERED"] = "1"
    cache_root = Path(config["cache_root"]).resolve()
    cache_root.mkdir(parents=True, exist_ok=True)
    env["XDG_CACHE_HOME"] = str(cache_root / "xdg")
    env["NUMBA_CACHE_DIR"] = str(cache_root / "numba")
    env["MPLCONFIGDIR"] = str(cache_root / "matplotlib")
    env["TMPDIR"] = str(cache_root / "tmp")
    for name in ("xdg", "numba", "matplotlib", "tmp"):
        (cache_root / name).mkdir(parents=True, exist_ok=True)
    command = [sys.executable, str(Path(__file__).resolve()), "--worker-config", str(worker_config)]
    start_time, peak, reason = time.monotonic(), 0, None
    with log_path.open("w", encoding="utf-8") as log:
        process = subprocess.Popen(command, stdout=log, stderr=subprocess.STDOUT, env=env)
    try:
        root = psutil.Process(process.pid)
    except psutil.Error as exc:
        process.wait()
        raise ResourceLimit(f"Celloc worker exited before its process limits could be applied: {exc}") from exc
    try:
        root.cpu_affinity(affinity)
    except (psutil.Error, OSError) as exc:
        process.kill()
        process.wait()
        raise ResourceLimit(f"Celloc CPU affinity could not be enforced: {exc}") from exc
    if sorted(root.cpu_affinity()) != affinity:
        root.kill()
        process.wait()
        raise ResourceLimit("Celloc worker did not inherit the declared CPU affinity")
    while process.poll() is None:
        rss = 0
        for item in [root] + root.children(recursive=True):
            try:
                rss += item.memory_info().rss
            except (psutil.NoSuchProcess, psutil.AccessDenied):
                pass
        peak = max(peak, rss)
        elapsed = time.monotonic() - start_time
        output_bytes = sum(item.stat().st_size for item in output.rglob("*") if item.is_file()) if output.exists() else 0
        if rss > memory_limit:
            reason = "process-tree RSS exceeded declared memory budget"
        elif elapsed > budget.timeout_seconds:
            reason = "wall time exceeded declared timeout"
        elif output_bytes > budget.max_output_gib * 1024**3:
            reason = "Celloc output exceeded declared limit"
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
    record = {"worker_exit_code": process.returncode, "sampled_peak_tree_rss_bytes": peak,
        "sample_interval_seconds": 0.2, "wall_seconds": time.monotonic() - start_time,
        "termination_reason": reason, "worker_log": str(log_path), "output_bytes": output_bytes,
        "effective_memory_limit_bytes": memory_limit,
        "protected_memory_reserve_bytes": inspection["protected_memory_reserve_bytes"],
        "cpu_affinity": affinity, "cpu_affinity_status": "enforced"}
    write_json(status_path, record)
    report_path = output / "producer_report.json"
    if report_path.is_file():
        _attach_supervisor_record(report_path, record)
    if reason or process.returncode != 0:
        write_json(output.with_name(output.name + ".failure.json"), {
            "status": "failed", "reason": reason or "worker_nonzero_exit",
            "worker_exit_code": process.returncode, "log": str(log_path),
            "preflight": inspection, "supervisor": record})
        raise RuntimeError(reason or f"Celloc producer worker exited with code {process.returncode}")
    if not report_path.is_file():
        raise RuntimeError("Celloc worker exited successfully without a producer report")
    return json.loads(report_path.read_text(encoding="utf-8"))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--config", type=Path, help="JSON file containing the frozen run configuration")
    parser.add_argument("--preflight-only", action="store_true",
                        help="validate frozen inputs and the full-path resource estimate without launching Celloc")
    parser.add_argument("--spatial", type=Path)
    parser.add_argument("--reference", type=Path)
    parser.add_argument("--capacities", type=Path)
    parser.add_argument("--spot-id-column")
    parser.add_argument("--capacity-column")
    parser.add_argument("--capacity-source")
    parser.add_argument("--capacity-dataset-id")
    parser.add_argument("--capacity-slice-id")
    parser.add_argument("--capacity-split-id")
    parser.add_argument("--paired-rna", type=Path)
    parser.add_argument("--celloc-source-root", type=Path)
    parser.add_argument("--output", type=Path)
    parser.add_argument("--cache-root", type=Path)
    parser.add_argument("--memory-gib", type=float, default=384)
    parser.add_argument("--disk-gib", type=float, default=48)
    parser.add_argument("--threads", type=int, default=16)
    parser.add_argument("--timeout-seconds", type=int, default=172_800)
    parser.add_argument("--max-output-gib", type=float, default=32)
    parser.add_argument("--worker-config", type=Path, help=argparse.SUPPRESS)
    args = parser.parse_args()
    if args.config:
        if args.worker_config or any(value is not None for value in (
                args.spatial, args.reference, args.capacities, args.output)):
            parser.error("--config cannot be combined with worker or individual input arguments")
        config = resolve_config_input_paths(
            json.loads(args.config.read_text(encoding="utf-8")), args.config)
        if args.preflight_only:
            budget = Budget(**config["producer_budget"])
            result = inspect_inputs(config["spatial"], config["reference"], config["capacities"],
                config["output"], budget, spot_id_column=config["spot_id_column"],
                capacity_column=config["capacity_column"], capacity_source=config["capacity_source"],
                paired_rna_path=config["paired_rna"])
            print(json.dumps(result, ensure_ascii=False, indent=2), flush=True)
            return
        print(json.dumps(supervise(config), ensure_ascii=False, indent=2), flush=True)
        return
    if args.preflight_only:
        parser.error("--preflight-only requires the frozen --config file")
    if args.worker_config:
        config = json.loads(args.worker_config.read_text(encoding="utf-8"))
        produce(config)
        return
    required = (args.spatial, args.reference, args.capacities, args.output,
                args.celloc_source_root, args.cache_root, args.spot_id_column,
                args.capacity_column, args.capacity_source, args.capacity_dataset_id,
                args.capacity_slice_id, args.capacity_split_id, args.paired_rna)
    if any(value is None for value in required):
        parser.error("all data, capacity provenance, source, output and cache arguments are required")
    budget = Budget(memory_gib=args.memory_gib, disk_gib=args.disk_gib,
        threads=args.threads, timeout_seconds=args.timeout_seconds,
        max_output_gib=args.max_output_gib)
    config = {"spatial": str(args.spatial.resolve()), "reference": str(args.reference.resolve()),
        "capacities": str(args.capacities.resolve()), "spot_id_column": args.spot_id_column,
        "capacity_column": args.capacity_column, "capacity_source": args.capacity_source,
        "capacity_dataset_id": args.capacity_dataset_id,
        "capacity_slice_id": args.capacity_slice_id, "capacity_split_id": args.capacity_split_id,
        "paired_rna": str(args.paired_rna.resolve()),
        "celloc_source_root": str(args.celloc_source_root.resolve()),
        "output": str(args.output.resolve()), "cache_root": str(args.cache_root.resolve()),
        "producer_budget": {"memory_gib": budget.memory_gib, "disk_gib": budget.disk_gib,
            "threads": budget.threads, "timeout_seconds": budget.timeout_seconds,
            "max_output_gib": budget.max_output_gib}}
    print(json.dumps(supervise(config), ensure_ascii=False, indent=2), flush=True)


if __name__ == "__main__":
    main()
