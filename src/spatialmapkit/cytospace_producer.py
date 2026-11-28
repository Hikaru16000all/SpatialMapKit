"""Resource-bounded invocation of the pinned CytoSPACE score-graph producer."""
import json
from pathlib import Path
import shutil

import anndata as ad
import h5py
import psutil

from .errors import ContractError, ResourceLimit
from .resources import Budget
from .workflow import code_identity, write_json


_REQUIRED_FIELDS = {
    "schema_version", "spatial", "reference", "capacity_file", "capacity_dataset_id",
    "capacity_slice_id", "capacity_split_id", "reference_cell_type", "cytospace_python",
    "plugin_script", "r_library_preload", "output_root", "output", "fraction_estimator_timeout_seconds",
    "mapping_timeout_seconds", "seed", "distance_metric", "budget",
}
_OPTIONAL_FIELDS = {"rscript", "r_library_user"}


def load_cytospace_producer_config(path):
    source = Path(path).resolve(strict=True)
    try:
        config = json.loads(source.read_text(encoding="utf-8"))
    except Exception as exc:
        raise ContractError(f"invalid CytoSPACE producer config: {exc}") from exc
    if (not isinstance(config, dict) or not _REQUIRED_FIELDS <= set(config)
            or set(config) - _REQUIRED_FIELDS - _OPTIONAL_FIELDS or config.get("schema_version") != 1
            or not isinstance(config["budget"], dict)):
        raise ContractError("CytoSPACE producer config fields do not match schema version 1")
    config.setdefault("rscript", None)
    config.setdefault("r_library_user", None)
    if config["rscript"] is None:
        config["rscript"] = shutil.which("Rscript")
    if config["rscript"] is None:
        raise ContractError("CytoSPACE producer requires Rscript from the Seurat 3.2.3 runtime")
    for key in ("spatial", "reference", "capacity_file", "cytospace_python", "plugin_script", "output_root", "output"):
        value = Path(config[key])
        config[key] = str((source.parent / value).resolve() if not value.is_absolute() else value.resolve())
    for key in ("rscript", "r_library_user"):
        if config[key] is not None:
            value = Path(config[key])
            config[key] = str((source.parent / value).resolve() if not value.is_absolute() else value.resolve())
    if not Path(config["rscript"]).is_file():
        raise ContractError("configured CytoSPACE Rscript does not exist")
    if config["r_library_user"] is not None and not Path(config["r_library_user"]).is_dir():
        raise ContractError("configured CytoSPACE R library does not exist")
    if config["r_library_preload"] is not None:
        value = Path(config["r_library_preload"])
        config["r_library_preload"] = str((source.parent / value).resolve() if not value.is_absolute() else value.resolve())
    try:
        config["budget"] = Budget(**config["budget"]).__dict__
    except (TypeError, ValueError) as exc:
        raise ContractError(f"invalid CytoSPACE producer resource budget: {exc}") from exc
    for key in ("fraction_estimator_timeout_seconds", "mapping_timeout_seconds", "seed"):
        if not isinstance(config[key], int) or isinstance(config[key], bool) or config[key] < (0 if key == "seed" else 1):
            raise ContractError(f"{key} must be a valid nonnegative/positive integer")
    if config["distance_metric"] not in {"Pearson_correlation", "Spearman_correlation", "Euclidean"}:
        raise ContractError("unsupported CytoSPACE distance metric")
    return config


def _h5ad_working_bytes(path):
    with h5py.File(path, "r") as handle:
        matrix = handle["X"]
        encoding = matrix.attrs.get("encoding-type", "array")
        if isinstance(encoding, bytes):
            encoding = encoding.decode("utf-8")
        shape = tuple(int(value) for value in matrix.attrs.get("shape", ()))
        if not shape and isinstance(matrix, h5py.Dataset):
            shape = tuple(int(value) for value in matrix.shape)
        if len(shape) != 2:
            raise ContractError(f"H5AD {path} has no two-dimensional X matrix")
        if encoding in {"csr_matrix", "csc_matrix"}:
            entries = int(matrix["data"].size)
            return entries * 128 + sum(shape) * 128
        return shape[0] * shape[1] * 64 + sum(shape) * 128


def inspect_cytospace_producer(config):
    inputs = ["spatial", "reference", "capacity_file", "cytospace_python", "plugin_script"]
    if config["r_library_preload"] is not None:
        inputs.append("r_library_preload")
    missing = [key for key in inputs if not Path(config[key]).is_file()]
    if missing:
        raise ContractError(f"CytoSPACE producer inputs are missing: {missing}")
    output = Path(config["output"])
    producer_output = Path(config["output_root"])
    if output.exists() or not output.parent.is_dir():
        raise ContractError("CytoSPACE operation output must be new under an existing parent")
    if producer_output != output / "producer":
        raise ContractError("CytoSPACE producer files must stay inside the supervised output directory")

    from .capacity import load_capacity_csv
    capacities, capacity_meta = load_capacity_csv(config["capacity_file"], config["spatial"],
        dataset_id=config["capacity_dataset_id"], slice_id=config["capacity_slice_id"],
        split_id=config["capacity_split_id"])
    spatial = ad.read_h5ad(config["spatial"], backed="r")
    reference = ad.read_h5ad(config["reference"], backed="r")
    try:
        if "spatial" not in spatial.obsm or config["reference_cell_type"] not in reference.obs:
            raise ContractError("CytoSPACE requires registered coordinates and reference cell-type labels")
        reference_features = set(map(str, reference.var_names))
        features = [str(name) for name in spatial.var_names if str(name) in reference_features]
        if len(features) < 2:
            raise ContractError("CytoSPACE needs at least two exact shared feature IDs")
        n_spatial, n_reference = spatial.n_obs, reference.n_obs
    finally:
        spatial.file.close()
        reference.file.close()

    slots = sum(capacities)
    positive_spots = sum(value > 0 for value in capacities)
    memory_estimate = (_h5ad_working_bytes(config["spatial"])
        + _h5ad_working_bytes(config["reference"])
        + 16 * min(64, len(features)) * (n_spatial + n_reference)
        + 256 * slots * slots + 128 * positive_spots * slots + 2_147_483_648)
    disk_estimate = (24 * len(features) * (n_spatial + n_reference)
        + 16 * slots * slots + 32 * positive_spots * slots + 2_147_483_648)
    budget = Budget(**config["budget"])
    if memory_estimate > budget.memory_gib * 1024**3:
        raise ResourceLimit("conservative CytoSPACE producer memory estimate exceeds the supervised budget")
    if disk_estimate > budget.max_output_gib * 1024**3:
        raise ResourceLimit("conservative CytoSPACE producer output estimate exceeds the output budget")
    available = int(psutil.virtual_memory().available)
    free_disk = int(shutil.disk_usage(output.parent).free)
    aggregate_fraction = 0.70
    if memory_estimate > available * 0.75 or budget.memory_gib * 1024**3 > available * aggregate_fraction:
        raise ResourceLimit("CytoSPACE static estimate or process-tree cap exceeds the live available-memory reserve")
    if free_disk < budget.disk_gib * 1024**3:
        raise ResourceLimit("free disk is below the declared CytoSPACE reserve")
    resources = {"budget": budget.__dict__, "estimated_working_bytes": memory_estimate,
        "estimate_not_measured": True, "available_memory_bytes": available,
        "free_disk_bytes": free_disk, "aggregate_memory_ceiling_bytes": int(available * 0.75),
        "supervisor_memory_floor_bytes": int(available * (1 - aggregate_fraction))}
    return {"operation": "cytospace_score_graph", "spatial_units": n_spatial,
        "reference_cells": n_reference, "shared_features": len(features),
        "capacity_slots": slots, "capacity_provenance": capacity_meta,
        "estimated_working_bytes": memory_estimate, "estimated_output_bytes": disk_estimate,
        "resource_estimate_kind": "conservative_static_bound_not_measured_RSS",
        "resource_preflight": resources, "aggregate_memory_drop_fraction": aggregate_fraction,
        "code_identity": code_identity()}


def run_cytospace_producer(config):
    import os
    import subprocess
    import sys

    inspection = inspect_cytospace_producer(config)
    budget = Budget(**config["budget"])
    output = Path(config["output"])
    producer_output = Path(config["output_root"])
    output.mkdir()
    args = [config["cytospace_python"], config["plugin_script"],
        "--spatial", config["spatial"], "--reference", config["reference"],
        "--capacities", config["capacity_file"],
        "--capacity-dataset-id", config["capacity_dataset_id"],
        "--capacity-slice-id", config["capacity_slice_id"],
        "--capacity-split-id", config["capacity_split_id"],
        "--reference-cell-type", config["reference_cell_type"],
        "--estimate-cell-type-fractions", "--output-root", str(producer_output),
        "--memory-gib", str(budget.memory_gib), "--disk-gib", str(budget.max_output_gib),
        "--fraction-estimator-timeout-seconds", str(config["fraction_estimator_timeout_seconds"]),
        "--mapping-timeout-seconds", str(config["mapping_timeout_seconds"]),
        "--seed", str(config["seed"]), "--distance-metric", config["distance_metric"]]
    if config["rscript"] is not None:
        args.extend(["--rscript", config["rscript"]])
    log = output / "producer.log"
    producer_env = os.environ.copy()
    if config["rscript"] is not None:
        rscript = Path(config["rscript"])
        producer_env["PATH"] = os.pathsep.join(
            (str(rscript.parent), producer_env.get("PATH", "")))
        r_library_path = str(rscript.parent.parent / "lib")
        producer_env["LD_LIBRARY_PATH"] = os.pathsep.join(
            (r_library_path, producer_env.get("LD_LIBRARY_PATH", "")))
    if config["r_library_user"] is not None:
        producer_env["R_LIBS_USER"] = config["r_library_user"]
    if config["r_library_preload"] is not None:
        producer_env["CYTOSPACE_R_LIBRARY_PRELOAD"] = config["r_library_preload"]
    with log.open("x", encoding="utf-8") as stream:
        completed = subprocess.run(args, stdout=stream, stderr=subprocess.STDOUT,
            env=producer_env, check=False)
    if completed.returncode:
        write_json(output / "failure.json", {"returncode": completed.returncode,
            "reason": "pinned CytoSPACE producer exited unsuccessfully", "log": str(log)})
        raise ResourceLimit(f"CytoSPACE producer exited with code {completed.returncode}")
    result_path = producer_output / "producer_result.json"
    mapping_config = producer_output / "mapping_config.json"
    if not result_path.is_file() or not mapping_config.is_file():
        raise ResourceLimit("CytoSPACE producer did not create its result and mapping configuration")
    result = json.loads(result_path.read_text(encoding="utf-8"))
    mapping = json.loads(mapping_config.read_text(encoding="utf-8"))
    mapping_output = Path(mapping_config).parent / mapping["output"]
    mapping_log = output / "mapping.log"
    with mapping_log.open("x", encoding="utf-8") as stream:
        mapped = subprocess.run([sys.executable, "-m", "spatialmapkit", "run", str(mapping_config)],
            stdout=stream, stderr=subprocess.STDOUT, env=os.environ.copy(), check=False)
    if mapped.returncode:
        write_json(output / "failure.json", {"returncode": mapped.returncode,
            "reason": "SpatialMapKit decoder exited unsuccessfully", "log": str(mapping_log),
            "producer_result": str(result_path)})
        raise ResourceLimit(f"SpatialMapKit decoder exited with code {mapped.returncode}")
    mapping_result = mapping_output / "mapping.json"
    if not mapping_result.is_file():
        raise ResourceLimit("SpatialMapKit decoder completed without mapping.json")
    result.update({"supervised_preflight": inspection, "producer_log": str(log),
        "mapping_config": str(mapping_config), "mapping_result": str(mapping_result),
        "mapping_log": str(mapping_log), "mapping_status": "completed",
        "output_root": str(producer_output)})
    write_json(output / "result.json", result)
    return result
