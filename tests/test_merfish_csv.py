import csv
import json

import anndata as ad
import numpy as np
import pytest

from spatialmapkit.errors import ContractError
from spatialmapkit.merfish_csv import audit_merfish_csv, stage_merfish_csv


def write_sources(directory):
    counts = directory / "counts.csv"
    rows = [
        ["", "Unnamed: 0", "GeneA", "Blank-1", "area", "position", "total_reads", "simpleClass", "x_um", "y_um"],
        ["0", "0", "1", "0", "10.0", "[1 2]", "2", "7", "100.25", "201.5"],
        ["1", "1", "0", "2", "12.0", "[3 4]", "3", "8", "103.0", "205.5"],
    ]
    with counts.open("w", newline="", encoding="utf-8") as stream:
        csv.writer(stream).writerows(rows)
    genes = directory / "genes.csv"
    with genes.open("w", newline="", encoding="utf-8") as stream:
        csv.writer(stream).writerows([["", "gene"], ["0", "GeneA"]])
    return counts, genes


def test_merfish_csv_staging_preserves_full_count_axis_and_audits_originals(tmp_path):
    counts, genes = write_sources(tmp_path)
    output = tmp_path / "staged.h5ad"
    staged = stage_merfish_csv(counts, genes, output, dataset_id="M067-test",
        export_version="Allen MERFISH cell table; software version not reported")
    assert staged["cells"] == 2
    assert staged["features"] == 2
    assert staged["features_not_in_gene_list"] == ["Blank-1"]
    data = ad.read_h5ad(output)
    assert data.obs_names.tolist() == ["0", "1"]
    assert data.var_names.tolist() == ["GeneA", "Blank-1"]
    assert "simpleClass" not in data.obs
    np.testing.assert_array_equal(data.X.toarray(), [[1, 0], [0, 2]])
    np.testing.assert_array_equal(data.obsm["spatial"], [[100.25, 201.5], [103, 205.5]])
    audited = audit_merfish_csv(counts, genes, output, memory_mib=128, block_rows=1)
    assert audited["status"] == "passed"
    assert audited["exact_original_counts_and_axes"] is True
    assert audited["label_column_excluded"] is True
    assert audited["software_version_reported_by_source"] is False
    json.dumps(audited, allow_nan=False)


@pytest.mark.parametrize("column,error", [
    ("GeneA", "measurements"),
    ("x_um", "coordinates"),
])
def test_merfish_csv_audit_rejects_changed_source_values_or_coordinates(tmp_path, column, error):
    counts, genes = write_sources(tmp_path)
    output = tmp_path / "staged.h5ad"
    stage_merfish_csv(counts, genes, output, dataset_id="M067-test", export_version="source table")
    data = ad.read_h5ad(output)
    if column == "GeneA":
        data.X[0, 0] = 9
    else:
        data.obsm["spatial"][0, 0] = 100.5
    data.write_h5ad(output)
    with pytest.raises(ContractError, match=error):
        audit_merfish_csv(counts, genes, output, memory_mib=128)


def test_merfish_csv_rejects_nonmatching_row_and_cell_ids(tmp_path):
    counts, genes = write_sources(tmp_path)
    with counts.open(encoding="utf-8", newline="") as stream:
        rows = list(csv.reader(stream))
    rows[1][0] = "9"
    with counts.open("w", newline="", encoding="utf-8") as stream:
        csv.writer(stream).writerows(rows)
    with pytest.raises(ContractError, match="indices disagree"):
        stage_merfish_csv(counts, genes, tmp_path / "staged.h5ad", dataset_id="M067-test", export_version="source table")
