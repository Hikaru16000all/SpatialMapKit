"""Bounded paired 10x RNA/protein reference preparation."""
import json
import gzip
from pathlib import Path
import h5py
from .errors import ContractError
from .resources import Budget, preflight


def load_paired_reference_config(path):
    path = Path(path).resolve()
    config = json.loads(path.read_text(encoding="utf-8"))
    if not isinstance(config, dict) or set(config) != {"schema_version", "source", "output", "budget"} or config["schema_version"] != 1:
        raise ContractError("paired reference config requires schema 1, source, output and budget")
    for key in ("source", "output"):
        if not isinstance(config[key], str) or not config[key].strip():
            raise ContractError(f"{key} must be a nonempty path")
        config[key] = str((path.parent / config[key]).resolve())
    Budget(**config["budget"])
    return config


def inspect_paired_reference(config):
    source, output = Path(config["source"]), Path(config["output"])
    if not source.exists() or output.exists() or not output.parent.is_dir():
        raise ContractError("source must exist and output must be new under an existing parent")
    if source.is_dir():
        files = [source / x for x in ("matrix.mtx.gz", "features.tsv.gz", "barcodes.tsv.gz")]
        if any(not x.is_file() for x in files):
            raise ContractError("10x matrix directory is incomplete")
        with gzip.open(files[0], "rt", encoding="utf-8") as stream:
            if stream.readline().strip().lower() != "%%matrixmarket matrix coordinate integer general":
                raise ContractError("unsupported Matrix Market header")
            line = next((line for line in stream if not line.startswith("%")), "")
            try:
                features, cells, entries = map(int, line.split())
            except ValueError as exc:
                raise ContractError("invalid Matrix Market dimensions") from exc
    else:
        with h5py.File(source, "r") as handle:
            matrix = handle["matrix"]
            features, cells = map(int, matrix["shape"][:])
            entries = matrix["data"].size
    if min(features, cells) <= 0 or entries < 0:
        raise ContractError("invalid paired source dimensions")
    estimate = entries * 64 + (features + cells) * 256 + 256 * 1024**2
    return dict(preflight(estimate, Budget(**config["budget"]), output.parent),
                operation="paired_reference_prepare", source_features=features, source_cells=cells,
                source_entries=entries, claim="preflight only; biological pairing and downstream use are not established")


def execute_paired_reference(config):
    from .paired_10x import prepare_paired_reference
    from .workflow import write_json
    inspection = inspect_paired_reference(config)
    result = prepare_paired_reference(config["source"], config["output"], memory_gib=Budget(**config["budget"]).memory_gib)
    output = Path(config["output"])
    write_json(output / "preflight.json", inspection)
    write_json(output / "run_config.json", dict(config, code_version=result["code_version"]))
    return result
