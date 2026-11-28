"""CytoSPACE-compatible RNA-derived spot-capacity estimates."""
import csv
import json
import math
from pathlib import Path

import anndata as ad
import numpy as np
from scipy import sparse

from . import __version__
from .errors import ContractError, ResourceLimit


CYTOSPACE_SOURCE_COMMIT = "6dfc9bd37d8c52697d86d4affd144a427619c81a"


def estimate_cytospace_rna_capacity(spatial_path, output_path, *, dataset_id,
                                    slice_id, split_id, mean_cell_numbers=5.0,
                                    layer=None, memory_mib=512, block_rows=128):
    """Apply CytoSPACE's CPM/log2 RNA-content interpolation in bounded row blocks."""
    source = Path(spatial_path)
    output = Path(output_path)
    manifest_path = output.with_suffix(output.suffix + ".manifest.json")
    if not source.is_file():
        raise ContractError("spatial RNA H5AD must exist")
    if output.exists() or manifest_path.exists() or not output.parent.is_dir():
        raise ContractError("capacity output and sidecar must be new files in an existing directory")
    if not math.isfinite(mean_cell_numbers) or mean_cell_numbers <= 0:
        raise ContractError("mean_cell_numbers must be a finite positive number")
    if not isinstance(memory_mib, int) or isinstance(memory_mib, bool) or memory_mib < 64:
        raise ContractError("memory budget must be at least 64 MiB")
    if not isinstance(block_rows, int) or isinstance(block_rows, bool) or block_rows < 1:
        raise ContractError("block_rows must be a positive integer")

    data = ad.read_h5ad(source, backed="r")
    try:
        spot_ids = [str(value) for value in data.obs_names.tolist()]
        if not spot_ids or len(set(spot_ids)) != len(spot_ids) or any(not value for value in spot_ids):
            raise ContractError("spatial RNA observation IDs must be nonempty and unique")
        if not data.var_names.is_unique or len(data.var_names) == 0:
            raise ContractError("spatial RNA feature IDs must be nonempty and unique")
        if layer is None:
            matrix = data.X
            layer_name = "X"
        else:
            if layer not in data.layers:
                raise ContractError(f"spatial RNA layer {layer!r} does not exist")
            matrix = data.layers[layer]
            layer_name = f"layers/{layer}"
        if len(matrix.shape) != 2 or tuple(matrix.shape) != (len(spot_ids), len(data.var_names)):
            raise ContractError("selected RNA matrix shape differs from the AnnData axes")

        estimated = (64 * 1024**2
                     + min(block_rows, len(spot_ids)) * len(data.var_names) * 8 * 3)
        if estimated > memory_mib * 1024**2:
            raise ResourceLimit("RNA capacity estimation exceeds the declared memory budget")

        rna_content = np.zeros(len(spot_ids), dtype=np.float64)
        for start in range(0, len(spot_ids), block_rows):
            stop = min(len(spot_ids), start + block_rows)
            block = matrix[start:stop, :]
            if sparse.issparse(block):
                source_values = np.asarray(block.data, dtype=np.float64)
                if (not np.isfinite(source_values).all() or (source_values < 0).any()
                        or not np.equal(source_values, np.floor(source_values)).all()):
                    raise ContractError("CytoSPACE RNA capacity estimation requires finite nonnegative integer counts")
                block = sparse.csr_matrix(block, dtype=np.float64)
                block.sum_duplicates()
                values = block.data
                if not np.isfinite(values).all() or (values < 0).any() or not np.equal(values, np.floor(values)).all():
                    raise ContractError("CytoSPACE RNA capacity estimation requires finite nonnegative integer counts")
                row_totals = np.asarray(block.sum(axis=1)).ravel()
                row_indices = np.repeat(np.arange(stop - start), np.diff(block.indptr))
                scaled = np.zeros_like(values)
                nonzero_totals = row_totals[row_indices] > 0
                scaled[nonzero_totals] = np.log2(
                    values[nonzero_totals] * (1e6 / row_totals[row_indices[nonzero_totals]]) + 1.0)
                rna_content[start:stop] = np.bincount(
                    row_indices, weights=scaled, minlength=stop - start)
            else:
                block = np.asarray(block, dtype=np.float64)
                if not np.isfinite(block).all() or (block < 0).any() or not np.equal(block, np.floor(block)).all():
                    raise ContractError("CytoSPACE RNA capacity estimation requires finite nonnegative integer counts")
                row_totals = block.sum(axis=1, dtype=np.float64)
                normalized = np.zeros_like(block)
                nonzero = row_totals > 0
                normalized[nonzero] = block[nonzero] * (1e6 / row_totals[nonzero, None])
                rna_content[start:stop] = np.log2(normalized + 1.0).sum(axis=1)

        minimum = float(rna_content.min())
        mean = float(rna_content.mean())
        if not mean > minimum:
            raise ContractError("CytoSPACE RNA capacity fit is undefined when all spots have equal RNA content")
        minimum_cells = 1 if minimum > 0 else 0
        slope, intercept = np.polyfit(
            np.asarray([minimum, mean]), np.asarray([minimum_cells, mean_cell_numbers]), 1)
        capacities_float = slope * rna_content + intercept
        capacities = capacities_float.astype(np.int64)
        if (capacities < 0).any():
            raise ContractError("CytoSPACE RNA capacity fit produced a negative cell count")

        with output.open("w", newline="", encoding="utf-8") as stream:
            writer = csv.writer(stream)
            writer.writerow(["dataset_id", "slice_id", "split_id", "spot_id", "cell_count",
                             "capacity_source", "mean_cell_numbers", "pipeline_version"])
            for spot_id, count in zip(spot_ids, capacities):
                writer.writerow([dataset_id, slice_id, split_id, spot_id, int(count),
                                 "cytospace_rna_estimate", mean_cell_numbers,
                                 f"spatialmapkit-{__version__}"])

        manifest = {
            "schema_version": 1,
            "status": "completed",
            "operation": "estimate_cytospace_rna_spot_capacity",
            "dataset_id": dataset_id,
            "slice_id": slice_id,
            "split_id": split_id,
            "capacity_source": "cytospace_rna_estimate",
            "input_h5ad": str(source.resolve()),
            "input_layer": layer_name,
            "spot_ids": spot_ids,
            "feature_count": len(data.var_names),
            "normalization": "per-spot CPM followed by log2(1 + CPM), summed over features",
            "fit": {
                "minimum_rna_content": minimum,
                "mean_rna_content": mean,
                "minimum_cell_numbers": minimum_cells,
                "mean_cell_numbers": float(mean_cell_numbers),
                "slope": float(slope),
                "intercept": float(intercept),
                "integer_conversion": "numpy int64 truncation, matching CytoSPACE 1.1.0",
            },
            "method_source": "CytoSPACE 1.1.0",
            "method_source_commit": CYTOSPACE_SOURCE_COMMIT,
            "truth_used": False,
            "memory_budget_mib": memory_mib,
            "block_rows": block_rows,
            "estimated_working_bytes": int(estimated),
            "capacity_table": str(output.resolve()),
            "claim": "RNA-derived capacity estimate; not independent cell-count truth",
        }
        manifest_path.write_text(json.dumps(manifest, indent=2, ensure_ascii=False) + "\n",
                                 encoding="utf-8")
        return {"status": "completed", "spots": len(spot_ids),
                "total_capacity": int(capacities.sum()),
                "capacity_source": "cytospace_rna_estimate",
                "estimated_working_bytes": int(estimated),
                "output": str(output), "manifest": str(manifest_path)}
    finally:
        data.file.close()
