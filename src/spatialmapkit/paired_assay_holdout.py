"""Bounded registered preparation for paired 10x RNA/protein holdouts."""
import gzip
import json
import math
from pathlib import Path
import re

import h5py
import numpy as np
import pandas as pd

from .errors import ContractError, ResourceLimit
from .matching import checked_ids
from .resources import Budget, preflight


def load_assay_holdout_config(path):
    path = Path(path).resolve()
    config = json.loads(path.read_text(encoding="utf-8"))
    required = {"schema_version", "source", "output", "budget"}
    optional = {"dataset_id", "cells_csv", "test_fraction", "seed", "memory_gib", "mapping_budget"}
    if (not isinstance(config, dict) or not required.issubset(config)
            or set(config) - required - optional or config["schema_version"] != 1):
        raise ContractError("paired assay holdout config requires schema 1, source, output and budget")
    for key in ("source", "output"):
        if not isinstance(config[key], str) or not config[key].strip():
            raise ContractError(f"{key} must be a nonempty path")
        config[key] = str((path.parent / config[key]).resolve())
    if "cells_csv" in config:
        if not isinstance(config["cells_csv"], str) or not config["cells_csv"].strip():
            raise ContractError("cells_csv must be a nonempty path")
        config["cells_csv"] = str((path.parent / config["cells_csv"]).resolve())
    if "dataset_id" in config and (not isinstance(config["dataset_id"], str)
            or not re.fullmatch(r"[A-Za-z0-9_-]+", config["dataset_id"])):
        raise ContractError("dataset_id must contain only letters, numbers, underscores or hyphens")
    test_fraction = config.get("test_fraction", 0.1)
    seed = config.get("seed", 20261113)
    memory_gib = config.get("memory_gib", 4)
    if (not isinstance(test_fraction, (int, float)) or isinstance(test_fraction, bool)
            or not math.isfinite(test_fraction) or not 0 < test_fraction < 1):
        raise ContractError("test_fraction must be finite and strictly between zero and one")
    if not isinstance(seed, int) or isinstance(seed, bool) or seed < 0:
        raise ContractError("seed must be a nonnegative integer")
    if not isinstance(memory_gib, (int, float)) or isinstance(memory_gib, bool) or not math.isfinite(memory_gib) or memory_gib <= 0:
        raise ContractError("memory_gib must be finite and positive")
    config["test_fraction"], config["seed"], config["memory_gib"] = float(test_fraction), seed, float(memory_gib)
    Budget(**config["budget"])
    if "mapping_budget" in config:
        allowed = {"memory_gib", "disk_gib", "threads", "timeout_seconds", "max_output_gib"}
        if not isinstance(config["mapping_budget"], dict) or set(config["mapping_budget"]) - allowed:
            raise ContractError("mapping_budget must contain only declared resource limit fields")
        Budget(**dict({"memory_gib": 8, "disk_gib": 4, "threads": 1,
                       "timeout_seconds": 2400, "max_output_gib": 4}, **config["mapping_budget"]))
    return config


def _source_axes(source):
    source = Path(source)
    if source.is_dir():
        paths = [source / name for name in ("matrix.mtx.gz", "features.tsv.gz", "barcodes.tsv.gz")]
        if any(not path.is_file() for path in paths):
            raise ContractError("10x directory must contain matrix.mtx.gz, features.tsv.gz and barcodes.tsv.gz")
        with gzip.open(paths[0], "rt", encoding="utf-8") as stream:
            if stream.readline().strip().lower() != "%%matrixmarket matrix coordinate integer general":
                raise ContractError("10x matrix must use integer coordinate Matrix Market format")
            line = next((value for value in stream if not value.startswith("%")), "")
            try:
                features, cells, entries = map(int, line.split())
            except ValueError as exc:
                raise ContractError("invalid Matrix Market dimensions") from exc
        with gzip.open(paths[1], "rt", encoding="utf-8") as stream:
            feature_rows = [line.rstrip("\r\n").split("\t") for line in stream]
        with gzip.open(paths[2], "rt", encoding="utf-8") as stream:
            cell_ids = checked_ids([line.rstrip("\r\n") for line in stream], "original barcodes")
        if len(feature_rows) != features or len(cell_ids) != cells or any(len(row) != 3 for row in feature_rows):
            raise ContractError("10x feature/barcode files do not match matrix dimensions")
        kinds = [row[2] for row in feature_rows]
        scaling_factor = None
    else:
        with h5py.File(source, "r") as handle:
            matrix = handle["matrix"]
            features, cells = map(int, matrix["shape"][:])
            entries = int(matrix["data"].size)
            cell_ids = checked_ids(matrix["barcodes"].asstr()[:].tolist(), "original barcodes")
            kinds = matrix["features"]["feature_type"].asstr()[:].tolist()
            scaling_factor = (float(handle.attrs["protein_scaling_factor"])
                              if "protein_scaling_factor" in handle.attrs else None)
        if len(kinds) != features or len(cell_ids) != cells:
            raise ContractError("10x source matrix and axes disagree")
    protein_types = {kind for kind in kinds if kind in {"Antibody Capture", "Protein Expression"}}
    if "Gene Expression" not in kinds or len(protein_types) != 1 or entries < 0:
        raise ContractError("paired source must contain Gene Expression and exactly one supported protein feature type")
    return {"features": features, "cells": cells, "entries": entries, "cell_ids": cell_ids,
            "protein_feature_type": next(iter(protein_types)), "protein_scaling_factor": scaling_factor}


def inspect_assay_holdout(config):
    source, output = Path(config["source"]), Path(config["output"])
    if not source.exists() or output.exists() or not output.parent.is_dir():
        raise ContractError("source must exist and output must be new under an existing parent")
    axes = _source_axes(source)
    n_test = max(1, int(math.ceil(axes["cells"] * config.get("test_fraction", 0.1))))
    if n_test >= axes["cells"] - n_test:
        raise ContractError("test split must leave more training references than query cells")
    if "cells_csv" in config:
        if source.is_dir():
            raise ContractError("cells_csv is supported only with a 10x HDF5 source")
        metadata = pd.read_csv(config["cells_csv"], compression="infer",
                               usecols=["cell_id", "x_centroid", "y_centroid"])
        metadata_ids = checked_ids(metadata["cell_id"].astype(str).tolist(), "10x cell metadata IDs")
        if metadata_ids != axes["cell_ids"]:
            raise ContractError("Xenium cells CSV must match the complete ordered HDF5 barcode axis")
        coordinates = metadata[["x_centroid", "y_centroid"]].to_numpy(dtype=np.float64)
        if not np.isfinite(coordinates).all():
            raise ContractError("Xenium cells CSV centroids must be finite")
    else:
        coordinates = None
    estimate = axes["entries"] * 64 + (axes["features"] + axes["cells"]) * 256 + 256 * 1024**2
    output_estimate = axes["entries"] * 48 + (axes["features"] + axes["cells"]) * 512 + 512 * 1024**2
    budget = Budget(**config["budget"])
    resources = preflight(estimate, budget, output.parent)
    if output_estimate > budget.max_output_gib * 1024**3:
        raise ResourceLimit("paired holdout output estimate exceeds declared maximum output size")
    if resources["free_disk_bytes"] < output_estimate + budget.disk_gib * 1024**3:
        raise ResourceLimit("insufficient disk for paired holdout outputs and declared reserve")
    return {"status": "passed", "operation": "paired_assay_holdout_prepare",
            "source_cells": axes["cells"], "source_features": axes["features"],
            "source_entries": axes["entries"], "query_cells": n_test,
            "training_cells": axes["cells"] - n_test,
            "protein_feature_type": axes["protein_feature_type"],
            "protein_scaling_factor": axes["protein_scaling_factor"],
            "spatial_coordinates_imported": coordinates is not None,
            "estimated_output_bytes": output_estimate,
            "claim": "preflight only; no method execution or evaluator truth access", **resources}


def execute_assay_holdout(config):
    from .paired_10x import prepare_assay_holdout
    from .workflow import code_identity, write_json
    inspection = inspect_assay_holdout(config)
    report = prepare_assay_holdout(config["source"], config["output"],
        test_fraction=config.get("test_fraction", 0.1), seed=config.get("seed", 20261113),
        memory_gib=config.get("memory_gib", 4), dataset_id=config.get("dataset_id"),
        cells_csv=config.get("cells_csv"), mapping_budget=config.get("mapping_budget"))
    output = Path(config["output"])
    write_json(output / "preflight.json", inspection)
    write_json(output / "run_config.json", dict(config, code_version=code_identity()))
    return report
