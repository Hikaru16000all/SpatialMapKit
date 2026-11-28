import csv
import importlib.util
import json
from pathlib import Path

import numpy as np
from scipy import sparse

from spatialmapkit.cli import main
from spatialmapkit.segmentation_spots import estimate_visium_spot_capacity


def test_capacity_assigns_each_label_once_and_writes_mapping_contract(tmp_path):
    labels = np.zeros((8, 14), dtype=np.int32)
    labels[1:3, 1:3] = 11
    labels[5:7, 11:13] = 22
    sparse.save_npz(tmp_path / "labels.npz", sparse.csr_matrix(labels))
    (tmp_path / "positions.csv").write_text(
        "barcode,in_tissue,array_row,array_col,pxl_row_in_fullres,pxl_col_in_fullres\n"
        "spot-a,1,0,0,2,2\nspot-b,1,0,1,5,11\nspot-out,0,0,2,2,7\n",
        encoding="utf-8")
    (tmp_path / "scalefactors.json").write_text(
        json.dumps({"spot_diameter_fullres": 6}), encoding="utf-8")

    result = estimate_visium_spot_capacity(
        tmp_path / "labels.npz", tmp_path / "positions.csv", tmp_path / "scalefactors.json",
        tmp_path / "capacities.csv", dataset_id="mouse-brain", slice_id="section-1",
        split_id="all", memory_mib=128)

    with (tmp_path / "capacities.csv").open(newline="", encoding="utf-8") as stream:
        reader = csv.DictReader(stream)
        rows = list(reader)
    assert result["assigned_objects"] == 2
    assert result["unassigned_objects"] == 0
    assert [row["spot_id"] for row in rows] == ["spot-a", "spot-b"]
    assert [row["cell_count"] for row in rows] == ["1", "1"]
    assert {row["capacity_source"] for row in rows} == {"image_estimate"}
    assert all(row["dataset_id"] == "mouse-brain" for row in rows)
    assert all(row["slice_id"] == "section-1" and row["split_id"] == "all" for row in rows)
    assert reader.fieldnames == ["dataset_id", "slice_id", "split_id", "spot_id", "cell_count",
                                 "capacity_source", "mean_cell_numbers", "pipeline_version"]
    plugin_path = Path(__file__).parents[1] / "examples/method_plugin/run_cytospace_score_graph.py"
    spec = importlib.util.spec_from_file_location("cytospace_plugin_capacity_contract", plugin_path)
    plugin = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(plugin)
    capacities, provenance = plugin.read_capacities(
        tmp_path / "capacities.csv", ["spot-a", "spot-b"], dataset_id="mouse-brain",
        slice_id="section-1", split_id="all")
    assert capacities.tolist() == [1, 1]
    assert provenance["capacity_source"] == "image_estimate"


def test_capacity_keeps_unassigned_objects_out_of_spot_counts(tmp_path):
    labels = np.zeros((4, 4), dtype=np.int32)
    labels[1, 1] = 1
    labels[3, 3] = 2
    sparse.save_npz(tmp_path / "labels.npz", sparse.csr_matrix(labels))
    (tmp_path / "positions.csv").write_text(
        "barcode,in_tissue,array_row,array_col,pxl_row_in_fullres,pxl_col_in_fullres\n"
        "spot-a,1,0,0,1,1\n", encoding="utf-8")
    (tmp_path / "scalefactors.json").write_text(
        json.dumps({"spot_diameter_fullres": 1}), encoding="utf-8")
    result = estimate_visium_spot_capacity(
        tmp_path / "labels.npz", tmp_path / "positions.csv", tmp_path / "scalefactors.json",
        tmp_path / "capacities.csv", dataset_id="d", slice_id="s", split_id="all",
        memory_mib=128)
    assert result["assigned_objects"] == 1
    assert result["unassigned_objects"] == 1
    assert result["total_capacity"] == 1


def test_capacity_cli_writes_mapping_ready_csv(tmp_path, capsys):
    labels = sparse.csr_matrix(np.array([[0, 0, 0], [0, 7, 0], [0, 0, 0]], dtype=np.int32))
    sparse.save_npz(tmp_path / "labels.npz", labels)
    (tmp_path / "positions.csv").write_text(
        "barcode,in_tissue,array_row,array_col,pxl_row_in_fullres,pxl_col_in_fullres\n"
        "spot-a,1,0,0,1,1\n", encoding="utf-8")
    (tmp_path / "scalefactors.json").write_text(
        json.dumps({"spot_diameter_fullres": 3}), encoding="utf-8")
    assert main([
        "estimate-visium-capacity", "--labels", str(tmp_path / "labels.npz"),
        "--positions", str(tmp_path / "positions.csv"),
        "--scalefactors", str(tmp_path / "scalefactors.json"),
        "--dataset-id", "d", "--slice-id", "s", "--split-id", "all",
        "--memory-mib", "128", "--output", str(tmp_path / "capacities.csv")]) == 0
    assert '"status": "completed"' in capsys.readouterr().out
    assert (tmp_path / "capacities.csv").is_file()
