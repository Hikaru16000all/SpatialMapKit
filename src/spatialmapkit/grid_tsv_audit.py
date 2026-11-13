"""Independently compare staged source-grid TSV values, IDs and coordinates."""
import csv
import gzip
import json
from pathlib import Path
import re
import anndata as ad
import numpy as np
from scipy import sparse

from .errors import ContractError
from .resources import Budget, preflight
from .workflow import code_identity, write_json


def load_grid_audit_config(path):
    path = Path(path).resolve()
    config = json.loads(path.read_text(encoding="utf-8"))
    if not isinstance(config, dict) or set(config) != {"schema_version", "source", "imported", "output", "budget"} or config["schema_version"] != 1:
        raise ContractError("grid audit requires schema 1, source, imported, output and budget")
    for key in ("source", "imported", "output"):
        if not isinstance(config[key], str) or not config[key].strip():
            raise ContractError(f"{key} must be a nonempty path")
        config[key] = str((path.parent / config[key]).resolve())
    Budget(**config["budget"])
    return config


def inspect_grid_audit(config):
    source, imported, output = map(Path, (config["source"], config["imported"], config["output"]))
    if not source.is_file() or not imported.is_file() or output.exists() or not output.parent.is_dir():
        raise ContractError("source and import must exist and output must be new")
    data = ad.read_h5ad(imported, backed="r")
    try:
        estimate = data.n_vars * 64 + data.n_obs * 1024 + 256 * 1024**2
        return dict(preflight(estimate, Budget(**config["budget"]), output.parent), operation="grid_tsv_audit",
                    spots=data.n_obs, features=data.n_vars)
    finally:
        data.file.close()


def execute_grid_audit(config):
    inspection = inspect_grid_audit(config)
    data = ad.read_h5ad(config["imported"], backed="r")
    try:
        coords = np.asarray(data.obsm["spatial"])
        with gzip.open(config["source"], "rt", encoding="utf-8", newline="") as f:
            rows = csv.reader(f, delimiter="\t")
            header = next(rows)
            if header[0] != "X" or header[1:] != data.var_names.tolist():
                raise ContractError("source and imported feature axes differ")
            count = 0
            for count, row in enumerate(rows, 1):
                if count > data.n_obs or len(row) != data.n_vars + 1 or row[0] != data.obs_names[count - 1]:
                    raise ContractError("source and imported spot axes differ")
                match = re.fullmatch(r"([0-9]+)x([0-9]+)", row[0])
                if not match or not np.array_equal(coords[count - 1], [int(match[1]), int(match[2])]):
                    raise ContractError("source grid IDs and imported coordinates differ")
                try:
                    expected = np.asarray(row[1:], dtype=np.int64)
                except (ValueError, OverflowError) as exc:
                    raise ContractError("source contains noninteger values") from exc
                observed = data.X[count - 1, :]
                observed = observed.toarray().ravel() if sparse.issparse(observed) else np.asarray(observed).ravel()
                if not np.array_equal(expected, observed):
                    raise ContractError(f"source and imported values differ at spot {row[0]}")
            if count != data.n_obs:
                raise ContractError("source and imported spot counts differ")
        result = {"operation": "grid_tsv_audit", "code_version": code_identity(), "spots": data.n_obs,
                  "features": data.n_vars, "all_source_values_exact": True, "all_axes_and_grid_coordinates_exact": True,
                  "physical_registration_verified": False, "capacity_verified": False}
    finally:
        data.file.close()
    output = Path(config["output"])
    output.mkdir()
    write_json(output / "preflight.json", inspection)
    write_json(output / "run_config.json", dict(config, code_version=result["code_version"]))
    write_json(output / "result.json", result)
    return result
