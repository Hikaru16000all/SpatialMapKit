"""Independent source audit for a directly imported Stereo-seq CellBin GEF."""
from pathlib import Path

import anndata as ad
import numpy as np
from scipy import sparse

from .errors import ContractError
from .workflow import write_json


def audit_cellbin_import(source_gef, imported_h5ad, *, dataset_id, output=None, block_rows=2048,
                         observation_id_strategy="source_cell_id"):
    """Compare every imported count and source identity/geometry field to the GEF."""
    import h5py

    if not isinstance(block_rows, int) or block_rows < 1:
        raise ContractError("Stereo-seq GEF audit block_rows must be a positive integer")
    source_gef, imported_h5ad = Path(source_gef), Path(imported_h5ad)
    with h5py.File(source_gef, "r") as gef:
        table = ad.read_h5ad(imported_h5ad, backed="r")
        try:
            return _audit_open_tables(gef, table, source_gef, imported_h5ad,
                                      dataset_id=dataset_id, output=output, block_rows=block_rows,
                                      observation_id_strategy=observation_id_strategy)
        finally:
            table.file.close()


def _audit_open_tables(gef, table, source_gef, imported_h5ad, *, dataset_id, output, block_rows,
                       observation_id_strategy):
    group = gef["cellBin"]
    cells, genes = group["cell"][:], group["gene"][:]
    if observation_id_strategy == "source_cell_id":
        cell_ids = [f"{dataset_id}:{int(value)}" for value in cells["id"]]
    elif observation_id_strategy == "spatial_coordinate":
        cell_ids = [f"{dataset_id}:xy:{int(x)}:{int(y)}" for x, y in zip(cells["x"], cells["y"])]
        if len(set(cell_ids)) != len(cell_ids):
            raise ContractError("source Stereo-seq cell coordinates are not unique for coordinate observation IDs")
    else:
        raise ContractError("unsupported Stereo-seq observation ID strategy")
    if len(set(cell_ids)) != len(cell_ids):
        raise ContractError("source Stereo-seq observation IDs are not unique")
    gene_ids = [value.decode("utf-8") if isinstance(value, (bytes, np.bytes_)) else str(value)
                for value in genes["geneID"]]
    if table.shape != (len(cells), len(genes)):
        raise ContractError("imported Stereo-seq H5AD dimensions differ from source GEF axes")
    if table.obs_names.tolist() != cell_ids or table.var_names.tolist() != gene_ids:
        raise ContractError("imported Stereo-seq H5AD cell or stable gene IDs/order differ from source GEF")
    if "source_gef_cell_id" not in table.obs or not np.array_equal(
            table.obs["source_gef_cell_id"].to_numpy(), cells["id"].astype(np.uint64)):
        raise ContractError("imported Stereo-seq source cell IDs differ from source GEF")
    expected_coordinates = np.column_stack((cells["x"], cells["y"]))
    if ("observation_id_strategy" not in table.uns.get("spatialmapkit_stereoseq_gef", {})
            or table.uns["spatialmapkit_stereoseq_gef"]["observation_id_strategy"]
            != observation_id_strategy):
        raise ContractError("imported Stereo-seq observation ID strategy differs from audit declaration")
    if "spatial" not in table.obsm or not np.array_equal(table.obsm["spatial"], expected_coordinates):
        raise ContractError("imported Stereo-seq centroids differ from source GEF coordinates")
    expected_names = [value.decode("utf-8") if isinstance(value, (bytes, np.bytes_)) else str(value)
                      for value in genes["geneName"]]
    if "gene_name" not in table.var or table.var["gene_name"].astype(str).tolist() != expected_names:
        raise ContractError("imported Stereo-seq display gene names differ from source GEF")
    expected_border = group["cellBorder"][:]
    if "cell_border_delta" not in table.obsm or not np.array_equal(
            table.obsm["cell_border_delta"], expected_border):
        raise ContractError("imported Stereo-seq cell-boundary deltas differ from source GEF")
    expected_border_valid = ~np.all(expected_border == 32767, axis=2)
    if "cell_border_valid" not in table.obsm or not np.array_equal(
            table.obsm["cell_border_valid"], expected_border_valid):
        raise ContractError("imported Stereo-seq cell-boundary padding mask differs from source GEF")

    dataset = group["cellExp"]
    offsets = cells["offset"].astype(np.int64)
    row_counts = cells["geneCount"].astype(np.int64)
    mismatched_values = 0
    compared_entries = 0
    for start in range(0, len(cells), block_rows):
        stop = min(start + block_rows, len(cells))
        entry_start = int(offsets[start])
        entry_stop = int(offsets[stop - 1] + row_counts[stop - 1])
        entries = dataset[entry_start:entry_stop]
        block_indptr = np.concatenate((np.array([0], dtype=np.int64),
            np.cumsum(row_counts[start:stop], dtype=np.int64)))
        expected = sparse.csr_matrix((entries["count"], entries["geneID"], block_indptr),
            shape=(stop - start, len(genes)))
        expected.sort_indices()
        observed = sparse.csr_matrix(table.X[start:stop])
        observed.sort_indices()
        if expected.shape != observed.shape:
            raise ContractError("imported Stereo-seq count block dimensions differ from source")
        difference = observed != expected
        mismatched_values += difference.nnz
        compared_entries += expected.nnz
    if mismatched_values:
        raise ContractError(f"imported Stereo-seq matrix differs from source in {mismatched_values} entries")
    report = {"status": "passed", "audit": "stereoseq_cellbin_gef_exact_source_audit_v1",
        "source_gef": str(source_gef), "imported_h5ad": str(imported_h5ad),
        "observation_id_strategy": observation_id_strategy,
        "observation_ids_unique": True,
        "observations": len(cells), "features": len(genes), "nonzero_entries": compared_entries,
        "cell_ids_and_order_exact": True, "stable_gene_ids_and_order_exact": True,
        "integer_counts_exact": True, "coordinate_values_exact": True,
        "display_gene_names_exact": True, "cell_border_deltas_and_mask_exact": True,
        "boundary_vertices_per_cell": int(expected_border.shape[1]), "block_rows": block_rows}
    if output is not None:
        write_json(output, report)
    return report
