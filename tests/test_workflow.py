import json
import os
from pathlib import Path
import subprocess
import sys

import anndata as ad
import numpy as np
import pandas as pd
import pytest

from spatialmapkit.errors import ContractError, InfeasibleMapping, ResourceLimit
from spatialmapkit.resources import Budget, preflight
from spatialmapkit.workflow import execute, inspect_run, load_config
from spatialmapkit.data import matrix_storage
from spatialmapkit.score_io import write_score_graph
from scipy import sparse


def make_case(tmp_path):
    reference = ad.AnnData(np.array([[1, 2, 7], [7, 2, 1], [2, 8, 1]], dtype=np.float32),
        obs=pd.DataFrame(index=["r1", "r2", "r3"]), var=pd.DataFrame(index=["g1", "g2", "g3"]))
    spatial = reference[[1, 0], :].copy()
    spatial.obs_names = ["s1", "s2"]
    spatial.obsm["spatial"] = np.array([[10, 20], [30, 40]])
    protein = ad.AnnData(np.array([[30, 31], [10, 11], [20, 21]], dtype=np.float32),
        obs=pd.DataFrame(index=["r3", "r1", "r2"]), var=pd.DataFrame(index=["p1", "p2"]))
    for name, data in [("reference", reference), ("spatial", spatial), ("protein", protein)]:
        data.write_h5ad(tmp_path / f"{name}.h5ad")
    path = tmp_path / "config.json"
    path.write_text(json.dumps({"schema_version": 1, "task": "cell_unique", "method": "pearson",
        "spatial": "spatial.h5ad", "reference": "reference.h5ad", "output": "run",
        "paired_modalities": {"protein": "protein.h5ad"},
        "budget": {"memory_gib": 2, "disk_gib": 0.001, "threads": 1, "timeout_seconds": 60}}))
    return path



def test_tangram_flat_tie_policy_requires_explicit_schema_version(tmp_path):
    path = make_case(tmp_path)
    config = json.loads(path.read_text())
    config["method"] = "tangram"
    config["method_parameters"] = {"flat_tie_policy": "retain"}
    path.write_text(json.dumps(config))
    with pytest.raises(ContractError, match="schema_version 2"):
        load_config(path)
    config["schema_version"] = 2
    path.write_text(json.dumps(config))
    assert load_config(path)["method_parameters"]["flat_tie_policy"] == "retain"
    config["method_parameters"] = {}
    path.write_text(json.dumps(config))
    with pytest.raises(ContractError, match="explicit Tangram flat_tie_policy retain"):
        load_config(path)
    config["method"] = "pearson"
    path.write_text(json.dumps(config))
    with pytest.raises(ContractError, match="defined only for Tangram"):
        load_config(path)

def test_run_preserves_original_values_and_coordinates(tmp_path):
    path = make_case(tmp_path)
    config = load_config(path)
    assert inspect_run(config)["spatial_shape"] == [2, 3]
    result = execute(config)
    assert result["status"] == "completed" and result["truth_read"] is False
    mapping = json.loads((tmp_path / "run/mapping.json").read_text())
    assert [p["reference_id"] for p in mapping["assignments"]] == ["r2", "r1"]
    protein = ad.read_h5ad(tmp_path / "run/transferred_protein.h5ad")
    np.testing.assert_array_equal(protein.X, [[20, 21], [10, 11]])
    np.testing.assert_array_equal(protein.obsm["spatial"], [[10, 20], [30, 40]])
    with pytest.raises(ContractError, match="already exists"):
        execute(config)


def test_truth_fields_rejected_before_any_run(tmp_path):
    path = make_case(tmp_path)
    config = json.loads(path.read_text())
    config["identity_truth"] = "secret.json"
    path.write_text(json.dumps(config))
    with pytest.raises(ContractError, match="forbidden"):
        load_config(path)
    assert not (tmp_path / "run").exists()


def test_preflight_blocks_budget_before_output_creation(tmp_path):
    path = make_case(tmp_path)
    config = load_config(path)
    config["budget"]["memory_gib"] = 0.001
    with pytest.raises(ResourceLimit):
        execute(config)
    assert not (tmp_path / "run").exists()


def test_tangram_native_scores_survive_unique_decoder_failure(tmp_path, monkeypatch):
    path = make_case(tmp_path)
    config = json.loads(path.read_text())
    config.update(method="tangram", schema_version=2,
                  method_parameters={"flat_tie_policy": "retain"})
    path.write_text(json.dumps(config))

    native_values = np.asarray([[0.4, 0.3, 0.3], [0.2, 0.2, 0.2]])
    decoder_support = np.asarray([[True, False, False], [False, False, False]])
    monkeypatch.setattr("spatialmapkit.tangram_adapter.native_scores",
        lambda *args, **kwargs: (native_values, decoder_support, {"method": "tangram_test"}))
    with pytest.raises(InfeasibleMapping):
        execute(load_config(path))

    with np.load(tmp_path / "run/native_scores.npz", allow_pickle=False) as archive:
        np.testing.assert_array_equal(archive["scores"], native_values)
        np.testing.assert_array_equal(archive["support"], decoder_support)
        np.testing.assert_array_equal(archive["native_support"], native_values > 0)
    assert (tmp_path / "run/failure.json").is_file()
    assert not (tmp_path / "run/mapping.json").exists()


def test_storage_estimate_reads_sparse_entries_and_full_axes(tmp_path):
    matrix = sparse.csr_matrix(([3., 4.], ([0, 2], [10, 20])), shape=(3, 100))
    ad.AnnData(matrix).write_h5ad(tmp_path / "sparse.h5ad")
    ad.AnnData(matrix.toarray()).write_h5ad(tmp_path / "dense.h5ad")
    sparse_info = matrix_storage(tmp_path / "sparse.h5ad")
    dense_info = matrix_storage(tmp_path / "dense.h5ad")
    assert sparse_info["shape"] == (3, 100) and sparse_info["sparse"]
    assert sparse_info["stored_entries"] == 2 and dense_info["stored_entries"] == 300
    assert sparse_info["working_bytes"] < dense_info["working_bytes"]


def test_spot_capacity_csv_aligns_by_id_and_preserves_source_provenance(tmp_path):
    path = make_case(tmp_path)
    capacity_file = tmp_path / "spot_capacity.csv"
    capacity_file.write_text(
        "dataset_id,slice_id,split_id,spot_id,cell_count,capacity_source,mean_cell_numbers,pipeline_version\n"
        "HER2ST,A1,all_shared,s2,2,cytospace_rna_training_panel_mcn5,5,cytospace_v1.1.0_training_panel\n"
        "HER2ST,A1,all_shared,s1,1,cytospace_rna_training_panel_mcn5,5,cytospace_v1.1.0_training_panel\n",
        encoding="utf-8")
    config = json.loads(path.read_text())
    config.update(task="spot_capacity", capacity_file="spot_capacity.csv",
        capacity_dataset_id="HER2ST", capacity_slice_id="A1", capacity_split_id="all_shared")
    path.write_text(json.dumps(config))
    loaded = load_config(path)
    assert loaded["capacities"] == [1, 2]
    assert loaded["capacity_source"] == "cytospace_rna_training_panel_mcn5"
    worker_config_path = tmp_path / "worker_config.json"
    worker_config_path.write_text(json.dumps(loaded))
    worker_config = load_config(worker_config_path)
    assert worker_config["capacity_provenance"] == loaded["capacity_provenance"]
    result = execute(loaded)
    assert result["status"] == "completed" and result["assignments"] == 3
    mapping = json.loads((tmp_path / "run/mapping.json").read_text())
    assert {row["spatial_id"] for row in mapping["assignments"]} == {"s1", "s2"}
    assert mapping["provenance"]["capacity_input"]["pipeline_version"] == "cytospace_v1.1.0_training_panel"


def test_external_score_graph_spot_capacity_transfers_original_paired_values(tmp_path):
    path = make_case(tmp_path)
    write_score_graph(tmp_path / "score_graph", row_indices=[0, 0, 0, 1, 1, 1],
        column_indices=[0, 1, 2, 0, 1, 2], scores=[8, 7, 0, 0, 6, 9],
        spatial_ids=["s1", "s2"], reference_ids=["r1", "r2", "r3"],
        method_id="external_capacity_test", source_version="1.0", score_semantics="similarity",
        adaptation="none", environment={"python": "test"})
    config = json.loads(path.read_text())
    config.update(task="spot_capacity", method="native_score_graph", score_graph="score_graph",
                  capacities=[1, 2], capacity_source="image_estimate")
    path.write_text(json.dumps(config))

    result = execute(load_config(path))
    mapping = json.loads((tmp_path / "run/mapping.json").read_text())
    protein = ad.read_h5ad(tmp_path / "run/transferred_protein.h5ad")
    assert result["status"] == "completed" and result["assignments"] == 3
    assert mapping["task"] == "spot_capacity"
    assert {spot: sum(item["spatial_id"] == spot for item in mapping["assignments"])
            for spot in ("s1", "s2")} == {"s1": 1, "s2": 2}
    assert len({item["reference_id"] for item in mapping["assignments"]}) == 3
    assert mapping["provenance"]["capacity_source"] == "image_estimate"
    assert mapping["provenance"]["native_score_manifest"]["method_id"] == "external_capacity_test"
    expected_protein = {"r1": [10, 11], "r2": [20, 21], "r3": [30, 31]}
    np.testing.assert_array_equal(protein.X,
        [expected_protein[item["reference_id"]] for item in mapping["assignments"]])


def test_spot_capacity_csv_requires_exact_spot_coverage(tmp_path):
    path = make_case(tmp_path)
    capacity_file = tmp_path / "spot_capacity.csv"
    capacity_file.write_text(
        "dataset_id,slice_id,split_id,spot_id,cell_count,capacity_source,mean_cell_numbers,pipeline_version\n"
        "HER2ST,A1,all_shared,s1,1,image_estimate,5,example-v1\n", encoding="utf-8")
    config = json.loads(path.read_text())
    config.update(task="spot_capacity", capacity_file="spot_capacity.csv",
        capacity_dataset_id="HER2ST", capacity_slice_id="A1", capacity_split_id="all_shared")
    path.write_text(json.dumps(config))
    with pytest.raises(ContractError, match="coverage differs"):
        load_config(path)


def test_bounded_cli_real_subprocess_and_separate_evaluator(tmp_path):
    path = make_case(tmp_path)
    env = dict(os.environ, PYTHONPATH=str(Path(__file__).resolve().parents[1] / "src"), PYTHONDONTWRITEBYTECODE="1")
    completed = subprocess.run([sys.executable, "-m", "spatialmapkit", "run", str(path)],
                               env=env, capture_output=True, text=True, timeout=75)
    assert completed.returncode == 0, completed.stderr
    usage = json.loads((tmp_path / "run/resource_usage.json").read_text())
    assert usage["worker_exit_code"] == 0 and usage["sampled_peak_tree_rss_bytes"] > 0
    if usage["cpu_affinity_status"] == "enforced":
        assert len(usage["cpu_affinity"]) == 1
    truth = tmp_path / "truth.json"
    truth.write_text(json.dumps({"s1": "r2", "s2": "r1"}))
    evaluated = subprocess.run([sys.executable, "-m", "spatialmapkit", "evaluate",
        str(tmp_path / "run/mapping.json"), "--identity-truth", str(truth),
        "--output", str(tmp_path / "evaluation.json")], env=env, capture_output=True, text=True, timeout=30)
    assert evaluated.returncode == 0, evaluated.stderr
    assert json.loads((tmp_path / "evaluation.json").read_text())["value"] == 1
