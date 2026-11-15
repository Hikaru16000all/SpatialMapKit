"""Stage an explicit row-per-grid-spot gzip TSV without inventing capacities."""
import csv
import gzip
import json
from pathlib import Path
import re

import anndata as ad
import numpy as np
import pandas as pd
from scipy import sparse

from .errors import ContractError
from .resources import Budget, preflight
from .workflow import code_identity, write_json


def load_grid_tsv_config(path):
    path = Path(path).resolve()
    config = json.loads(path.read_text(encoding="utf-8"))
    required = {"schema_version", "source", "output", "dataset_id", "max_spots", "budget"}
    if not isinstance(config, dict) or set(config) != required or config["schema_version"] != 1:
        raise ContractError("grid TSV config requires schema 1, source, output, dataset ID, max_spots and budget")
    for key in ("source", "output"):
        if not isinstance(config[key], str) or not config[key].strip():
            raise ContractError(f"{key} must be a nonempty path")
        config[key] = str((path.parent / config[key]).resolve())
    if not isinstance(config["dataset_id"], str) or not config["dataset_id"].strip() or type(config["max_spots"]) is not int or config["max_spots"] < 1:
        raise ContractError("dataset ID and positive max_spots are required")
    Budget(**config["budget"])
    return config


def inspect_grid_tsv(config):
    source, output = Path(config["source"]), Path(config["output"])
    if not source.is_file() or output.exists() or not output.parent.is_dir():
        raise ContractError("source must exist and output must be new under an existing parent")
    with gzip.open(source, "rt", encoding="utf-8", newline="") as f:
        header = next(csv.reader(f, delimiter="\t"), [])
    if len(header) < 3 or header[0] != "X" or any(not x.strip() for x in header[1:]) or len(set(header[1:])) != len(header) - 1:
        raise ContractError("source header must have X followed by unique nonempty feature IDs")
    estimate = config["max_spots"] * (len(header) - 1) * 96 + 512 * 1024**2
    return dict(preflight(estimate, Budget(**config["budget"]), output.parent), operation="grid_tsv_stage",
                source_features=len(header) - 1, max_spots=config["max_spots"],
                coordinate_unit="source_grid_index", capacity_provided=False)


def execute_grid_tsv(config):
    inspection = inspect_grid_tsv(config)
    values, columns, pointers, ids, coordinates = [], [], [0], [], []
    with gzip.open(config["source"], "rt", encoding="utf-8", newline="") as f:
        rows = csv.reader(f, delimiter="\t")
        features = next(rows)[1:]
        for line, row in enumerate(rows, 2):
            if len(ids) >= config["max_spots"] or len(row) != len(features) + 1:
                raise ContractError(f"source row {line} exceeds declared bounds or has wrong width")
            match = re.fullmatch(r"([0-9]+)x([0-9]+)", row[0])
            if not match:
                raise ContractError(f"source row {line} has an invalid explicit grid ID")
            try:
                counts = np.asarray(row[1:], dtype=np.int64)
            except (ValueError, OverflowError) as exc:
                raise ContractError(f"source row {line} contains noninteger measurements") from exc
            if (counts < 0).any():
                raise ContractError(f"source row {line} contains negative measurements")
            nz = np.flatnonzero(counts)
            values.extend(counts[nz].tolist())
            columns.extend(nz.tolist())
            pointers.append(len(values))
            ids.append(row[0])
            coordinates.append((int(match[1]), int(match[2])))
    if not ids or len(set(ids)) != len(ids) or len(set(coordinates)) != len(coordinates):
        raise ContractError("source spot IDs and grid coordinates must be unique and nonempty")
    matrix = sparse.csr_matrix((np.asarray(values, dtype=np.int64), np.asarray(columns, dtype=np.int32),
                                np.asarray(pointers, dtype=np.int64)), shape=(len(ids), len(features)))
    data = ad.AnnData(matrix, obs=pd.DataFrame(index=pd.Index(ids, name="spot_id")),
                      var=pd.DataFrame(index=pd.Index(features, name="feature_id")))
    data.obsm["spatial"] = np.asarray(coordinates, dtype=np.int32)
    data.uns["spatialmapkit_input"] = {"dataset_id": config["dataset_id"], "platform": "source_grid_tsv",
        "spatial_unit": "spot", "coordinate_unit": "source_unit", "coordinate_system": "source_grid_x_by_y",
        "counts_semantics": "source integer values; upstream provenance not independently established",
        "capacity_provided": False}
    output = Path(config["output"])
    output.mkdir()
    data.write_h5ad(output / "spatial.h5ad", compression="gzip")
    result = {"operation": "grid_tsv_stage", "code_version": code_identity(), "spots": len(ids),
              "features": len(features), "stored_values": matrix.nnz, "capacity_provided": False,
              "physical_registration_verified": False, "claim": "source grid and integer values staged; not a feasible mapping task"}
    write_json(output / "preflight.json", inspection)
    write_json(output / "run_config.json", dict(config, code_version=result["code_version"]))
    write_json(output / "result.json", result)
    return result
