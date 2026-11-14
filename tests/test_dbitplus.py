import json

import pytest

from spatialmapkit.dbitplus import load_dbitplus_config
from spatialmapkit.errors import ContractError
from spatialmapkit.operations import declared_paths


@pytest.mark.parametrize("cell_table_key", ["codex_cells", "registered_cells"])
def test_registered_cell_table_config_accepts_current_and_legacy_key(tmp_path, cell_table_key):
    config = {
        "schema_version": 1,
        "source_matrix": "matrix.tsv.gz",
        "spot_catalogue": "positions.txt.gz",
        "reference": "reference.h5ad",
        cell_table_key: "registered_cells.csv.gz",
        "output": "prepared",
        "dataset_id": "dataset",
        "slice_id": "slice",
        "split_id": "split",
        "chunk_rows": 64,
        "budget": {"memory_gib": 8, "disk_gib": 2, "threads": 1,
                   "timeout_seconds": 1800, "max_output_gib": 3},
    }
    config_path = tmp_path / "prepare.json"
    config_path.write_text(json.dumps(config), encoding="utf-8")

    loaded = load_dbitplus_config(config_path)

    assert loaded["registered_cells"] == str((tmp_path / "registered_cells.csv.gz").resolve())
    assert declared_paths("dbitplus_prepare", loaded)[3] == loaded["registered_cells"]


def test_registered_cell_table_config_rejects_conflicting_legacy_and_current_keys(tmp_path):
    config = {
        "schema_version": 1,
        "source_matrix": "matrix.tsv.gz",
        "spot_catalogue": "positions.txt.gz",
        "reference": "reference.h5ad",
        "codex_cells": "old.csv.gz",
        "registered_cells": "new.csv.gz",
        "output": "prepared",
        "dataset_id": "dataset",
        "slice_id": "slice",
        "split_id": "split",
        "chunk_rows": 64,
        "budget": {"memory_gib": 8, "disk_gib": 2, "threads": 1,
                   "timeout_seconds": 1800, "max_output_gib": 3},
    }
    config_path = tmp_path / "prepare.json"
    config_path.write_text(json.dumps(config), encoding="utf-8")

    with pytest.raises(ContractError, match="missing or unknown fields"):
        load_dbitplus_config(config_path)
