"""Evaluator-only fragment-to-fixed-tile truth preparation."""
import csv
import gzip
import json
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
from scipy import sparse

from .errors import ContractError, ResourceLimit
from .data import matrix_shape
from .matching import checked_ids
from .resources import Budget, preflight
from .workflow import code_identity, write_json

_MM10_CANONICAL = {f"chr{i}" for i in range(1, 20)} | {"chrX", "chrY", "chrM"}


def load_spatial_atac_truth_config(path):
    path = Path(path).resolve(strict=True)
    try:
        config = json.loads(path.read_text(encoding="utf-8"))
    except Exception as exc:
        raise ContractError(f"invalid spatial ATAC truth config: {exc}") from exc
    required = {"schema_version", "source_fragments", "spatial_query", "peak_registry", "barcode_suffix",
                "output", "dataset_id", "peak_registry_id", "genome_build", "tile_size", "budget"}
    if (not isinstance(config, dict) or set(config) != required or config["schema_version"] != 1
            or not isinstance(config["budget"], dict)):
        raise ContractError("spatial ATAC truth config has invalid fields or schema_version")
    for key in ("source_fragments", "spatial_query", "peak_registry", "output"):
        if not isinstance(config[key], str) or not config[key].strip():
            raise ContractError(f"{key} must be a nonempty path")
        config[key] = str((path.parent / config[key]).resolve())
    for key in ("dataset_id", "peak_registry_id", "genome_build"):
        if not isinstance(config[key], str) or not config[key].strip():
            raise ContractError(f"{key} must be a nonempty string")
    if not isinstance(config["barcode_suffix"], str) or any(char.isspace() for char in config["barcode_suffix"]):
        raise ContractError("barcode_suffix must be a string without whitespace; use an empty string for exact IDs")
    if (not isinstance(config["tile_size"], int) or isinstance(config["tile_size"], bool)
            or config["tile_size"] <= 0):
        raise ContractError("tile_size must be a positive integer")
    try:
        config["budget"] = Budget(**config["budget"]).__dict__
    except (TypeError, ValueError) as exc:
        raise ContractError(f"invalid spatial ATAC truth resource budget: {exc}") from exc
    return config


def _load_registry(path, tile_size):
    lookup, tile_ids, rows = {}, [], []
    with Path(path).open("r", encoding="utf-8", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        required = {"tile_id", "chrom", "start", "end", "width_bp"}
        if reader.fieldnames is None or not required.issubset(reader.fieldnames):
            raise ContractError("peak registry requires tile_id, chrom, start, end and width_bp columns")
        for line_number, record in enumerate(reader, start=2):
            try:
                tile_id = record["tile_id"]
                chrom = record["chrom"]
                start, end, width = int(record["start"]), int(record["end"]), int(record["width_bp"])
            except (TypeError, ValueError, KeyError) as exc:
                raise ContractError(f"invalid peak registry row {line_number}") from exc
            if (not tile_id or not chrom or start < 0 or end - start != tile_size or width != tile_size
                    or tile_id != f"{chrom}:{start}-{end}" or (chrom, start) in lookup):
                raise ContractError(f"invalid or duplicate fixed-tile registry row {line_number}")
            lookup[(chrom, start)] = len(tile_ids)
            tile_ids.append(tile_id)
            rows.append((chrom, start, end, width))
    if not tile_ids:
        raise ContractError("peak registry is empty")
    return lookup, tile_ids, rows


def inspect_spatial_atac_truth(config):
    source = Path(config["source_fragments"])
    query = Path(config["spatial_query"])
    registry = Path(config["peak_registry"])
    output = Path(config["output"])
    if (not source.is_file() or not query.is_file() or not registry.is_file()
            or output.exists() or not output.parent.is_dir()):
        raise ContractError("fragments, query and registry must exist; output must be new under an existing parent")
    n_units, _ = matrix_shape(query)
    _, tile_ids, _ = _load_registry(registry, config["tile_size"])
    source_bytes = source.stat().st_size
    estimated = source_bytes * 32 + len(tile_ids) * 256 + 512 * 1024**2
    budget = Budget(**config["budget"])
    resources = preflight(estimated, budget, output.parent)
    output_estimate = min(n_units * len(tile_ids) * 8, source_bytes * 32)
    if output_estimate > budget.max_output_gib * 1024**3:
        raise ResourceLimit("spatial ATAC truth output estimate exceeds its declared output limit")
    return {"status": "passed", "operation": "spatial_atac_truth_prepare",
        "query_units": n_units, "registry_features": len(tile_ids),
        "fragment_bytes": source_bytes, "estimated_output_bytes": output_estimate,
        "truth_read": "evaluator_only", "method_input": False, **resources,
        "claim": "truth-preparation preflight only; no mapping or evaluator score generated"}


def prepare_spatial_atac_truth(config):
    inspection = inspect_spatial_atac_truth(config)
    query = ad.read_h5ad(config["spatial_query"], backed="r")
    try:
        query_ids = checked_ids(query.obs_names.tolist(), "spatial query IDs")
    finally:
        query.file.close()
    barcode_to_row = {barcode: row for row, barcode in enumerate(query_ids)}
    registry_lookup, tile_ids, tile_rows = _load_registry(config["peak_registry"], config["tile_size"])
    counts = sparse.csr_matrix((len(query_ids), len(tile_ids)), dtype=np.int64)
    seen_barcodes, excluded_barcodes, barcode_sources = set(), set(), {}
    scanned = comments = invalid = excluded_contigs = uncovered_fragments = processed_fragments = 0
    suffix_normalized_fragments = exact_query_fragments = 0
    row_buffer, col_buffer, value_buffer = [], [], []
    source = Path(config["source_fragments"])
    opener = gzip.open if source.suffix in {".gz", ".bgz"} else open
    output = Path(config["output"])
    output.mkdir(parents=True, exist_ok=False)
    try:
        with opener(source, "rt", encoding="utf-8", newline="") as handle:
            for raw in handle:
                scanned += 1
                line = raw.rstrip("\n")
                if not line or line.startswith("#"):
                    comments += 1
                    continue
                fields = line.split("\t")
                if len(fields) != 5:
                    invalid += 1
                    continue
                chrom, start_text, end_text, barcode, value_text = fields
                raw_barcode = barcode
                suffix = config["barcode_suffix"]
                if suffix and barcode.endswith(suffix):
                    barcode = barcode[:-len(suffix)]
                try:
                    start, end, value = int(start_text), int(end_text), int(value_text)
                    if start < 0 or end <= start or value < 0:
                        raise ValueError
                except ValueError:
                    invalid += 1
                    continue
                row = barcode_to_row.get(barcode)
                if row is None:
                    excluded_barcodes.add(barcode)
                    continue
                previous_source = barcode_sources.setdefault(barcode, raw_barcode)
                if previous_source != raw_barcode:
                    raise ContractError(f"multiple fragment barcodes normalize to spatial query ID {barcode}")
                if raw_barcode == barcode:
                    exact_query_fragments += 1
                else:
                    suffix_normalized_fragments += 1
                seen_barcodes.add(barcode)
                processed_fragments += 1
                if value == 0:
                    continue
                if chrom not in _MM10_CANONICAL:
                    excluded_contigs += 1
                    continue
                first = (start // config["tile_size"]) * config["tile_size"]
                last = ((end - 1) // config["tile_size"]) * config["tile_size"]
                found = False
                for tile_start in range(first, last + config["tile_size"], config["tile_size"]):
                    col = registry_lookup.get((chrom, tile_start))
                    if col is not None:
                        row_buffer.append(row)
                        col_buffer.append(col)
                        value_buffer.append(value)
                        found = True
                if not found:
                    uncovered_fragments += 1
                if len(row_buffer) >= 1_000_000:
                    chunk = sparse.coo_matrix((value_buffer, (row_buffer, col_buffer)),
                        shape=counts.shape, dtype=np.int64).tocsr()
                    counts = counts + chunk
                    counts.sum_duplicates()
                    row_buffer, col_buffer, value_buffer = [], [], []
        if invalid:
            raise ContractError(f"fragment input contains {invalid} malformed rows")
        if row_buffer:
            chunk = sparse.coo_matrix((value_buffer, (row_buffer, col_buffer)),
                shape=counts.shape, dtype=np.int64).tocsr()
            counts = counts + chunk
            counts.sum_duplicates()
        selected_rows = [row for row, barcode in enumerate(query_ids) if barcode in seen_barcodes]
        if not selected_rows:
            raise ContractError("no spatial query barcodes were found in evaluator fragments")
        common_ids = [query_ids[row] for row in selected_rows]
        observed = counts[selected_rows, :].tocsr()
        var = pd.DataFrame({"chrom": [row[0] for row in tile_rows],
            "start": [row[1] for row in tile_rows], "end": [row[2] for row in tile_rows],
            "width_bp": [row[3] for row in tile_rows],
            "genome_build": config["genome_build"],
            "peak_registry_id": config["peak_registry_id"]}, index=tile_ids)
        result = ad.AnnData(observed, obs=pd.DataFrame({"dataset_id": config["dataset_id"]}, index=common_ids), var=var)
        identity = code_identity()
        result.uns["spatialmapkit_truth"] = {"role": "evaluator_only_truth",
            "modality": "atac", "score_semantics": "fragment_count_per_fixed_tile",
            "tile_size": config["tile_size"], "genome_build": config["genome_build"],
            "peak_registry_id": config["peak_registry_id"], "source_fragments": str(source.resolve()),
            "barcode_suffix_removed": config["barcode_suffix"],
            "adapter_version": "spatial_atac_fragment_adapter_v2", "code_version": identity,
            "method_input": False}
        output_file = output / "observed_atac.h5ad"
        result.write_h5ad(output_file)
        written = ad.read_h5ad(output_file)
        if (written.obs_names.tolist() != common_ids or written.var_names.tolist() != tile_ids
                or (written.X != observed).nnz):
            raise ContractError("written evaluator ATAC truth differs from computed axes or counts")
        report = {"status": "completed", "operation": "spatial_atac_truth_prepare",
            "dataset_id": config["dataset_id"], "query_units": len(query_ids),
            "observed_units": len(common_ids), "unobserved_query_units": len(query_ids) - len(common_ids),
            "registry_features": len(tile_ids), "nonzero_entries": int(observed.nnz),
            "query_barcodes_without_registry_overlap": int(np.sum(np.asarray(observed.getnnz(axis=1)).ravel() == 0)),
            "lines_scanned": scanned, "processed_query_fragments": processed_fragments, "comment_lines": comments,
            "barcode_suffix_removed": config["barcode_suffix"],
            "query_fragment_rows_exact_barcode": exact_query_fragments,
            "query_fragment_rows_suffix_normalized": suffix_normalized_fragments,
            "query_barcodes_matched": len(seen_barcodes),
            "noncanonical_contig_rows": excluded_contigs,
            "fragments_without_registry_overlap": uncovered_fragments,
            "fragment_only_barcodes": len(excluded_barcodes),
            "truth_read": "evaluator_only", "method_input": False,
            "code_version": identity,
            "output": str(output_file), "preflight": inspection,
            "claim": "measured evaluator-only ATAC counts over exact query/reference peak axis; uncovered query units are omitted, never zero-filled"}
        write_json(output / "result.json", report)
        return report
    except Exception as exc:
        write_json(output / "failure.json", {"status": "failed", "operation": "spatial_atac_truth_prepare",
            "error_type": type(exc).__name__, "reason": str(exc), "partial_output_is_not_success": True})
        raise
