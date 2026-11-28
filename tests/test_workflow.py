import json
import os
from pathlib import Path
import subprocess
import sys
import zipfile

import anndata as ad
import numpy as np
import pandas as pd
import pytest

from spatialmapkit.errors import ContractError, InfeasibleMapping, ResourceLimit
from spatialmapkit.resources import Budget, preflight
from spatialmapkit.workflow import execute, inspect_run, load_config
from spatialmapkit.data import matrix_storage
from spatialmapkit.modality_evaluation import evaluate_modality
from spatialmapkit.score_io import write_score_graph
from scipy import sparse


def provide_pinned_tangram_metadata(monkeypatch):
    import spatialmapkit.workflow as workflow_module

    current_version = workflow_module.version
    monkeypatch.setattr(workflow_module, "version",
        lambda package: "1.0.4" if package == "tangram-sc" else current_version(package))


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


def test_run_preserves_original_values_and_coordinates(tmp_path):
    path = make_case(tmp_path)
    config = load_config(path)
    inspection = inspect_run(config)
    assert inspection["spatial_shape"] == [2, 3]
    assert inspection["spatial_ids_checked"] == 2
    assert inspection["reference_ids_checked"] == 3
    assert inspection["paired_modality_axes"]["protein"] == {
        "rows": 3, "features": 2, "reference_ids_covered": 3,
        "row_order_matches_reference": False}
    result = execute(config)
    assert result["status"] == "completed" and result["truth_read"] is False
    mapping = json.loads((tmp_path / "run/mapping.json").read_text())
    assert [p["reference_id"] for p in mapping["assignments"]] == ["r2", "r1"]
    protein = ad.read_h5ad(tmp_path / "run/transferred_protein.h5ad")
    np.testing.assert_array_equal(protein.X, [[20, 21], [10, 11]])
    np.testing.assert_array_equal(protein.obsm["spatial"], [[10, 20], [30, 40]])
    with pytest.raises(ContractError, match="already exists"):
        execute(config)


def test_sparse_candidate_workflow_records_approximation_and_scores(tmp_path):
    path = make_case(tmp_path)
    config_data = json.loads(path.read_text())
    config_data.update(method_parameters={"candidate_mode": "sparse_candidates",
        "candidate_k": 1, "max_candidate_k": 3, "block_rows": 1}, output="candidate_run")
    path.write_text(json.dumps(config_data))
    config = load_config(path)

    inspection = inspect_run(config)
    assert inspection["scoring_mode"] == "sparse_candidates"
    result = execute(config)
    mapping = json.loads((tmp_path / "candidate_run/mapping.json").read_text())
    assert result["status"] == "completed"
    assert mapping["provenance"]["candidate_global_optimum_guaranteed"] is False
    assert mapping["provenance"]["scoring_mode"] == "sparse_candidates"
    with np.load(tmp_path / "candidate_run/candidate_scores.npz", allow_pickle=False) as graph:
        assert graph["row_indices"].shape == graph["column_indices"].shape == graph["scores"].shape


def test_signed_zero_sum_expression_runs_with_pearson(tmp_path):
    path = make_case(tmp_path)
    config_data = json.loads(path.read_text())
    config_data["paired_modalities"] = {}
    config_data["output"] = "signed_run"
    path.write_text(json.dumps(config_data))
    reference = ad.read_h5ad(tmp_path / "reference.h5ad")
    reference.X = np.array([[1., -1., 0.], [-1., 1., 0.], [1., 0., -1.]])
    reference.write_h5ad(tmp_path / "reference.h5ad")
    spatial = ad.read_h5ad(tmp_path / "spatial.h5ad")
    spatial.X = np.array([[1., -1., 0.], [-1., 1., 0.]])
    spatial.write_h5ad(tmp_path / "spatial.h5ad")

    result = execute(load_config(path))
    assert result["status"] == "completed"


def test_rna_transfer_reuses_reference_when_same_configured_path(tmp_path, monkeypatch):
    path = make_case(tmp_path)
    config_data = json.loads(path.read_text())
    config_data.update(paired_modalities={"rna": "reference.h5ad"}, output="rna_reuse_run")
    path.write_text(json.dumps(config_data))
    config = load_config(path)

    baseline_data = dict(config, paired_modalities={}, output=str(tmp_path / "baseline_run"))
    baseline = inspect_run(baseline_data)
    inspection = inspect_run(config)
    assert inspection["estimated_working_bytes"] == baseline["estimated_working_bytes"]

    import spatialmapkit.workflow as workflow_module
    original_read_matrix = workflow_module.read_matrix
    reference_loads = 0

    def count_reference_reads(matrix_path):
        nonlocal reference_loads
        if str(matrix_path) == config["reference"]:
            reference_loads += 1
        return original_read_matrix(matrix_path)

    monkeypatch.setattr(workflow_module, "read_matrix", count_reference_reads)
    result = execute(config)
    assert result["status"] == "completed"
    assert reference_loads == 1

    selected = ad.read_h5ad(tmp_path / "rna_reuse_run/selected_reference_rna.h5ad")
    transferred = ad.read_h5ad(tmp_path / "rna_reuse_run/transferred_rna.h5ad")
    np.testing.assert_array_equal(selected.X, transferred.X)
    assert selected.var_names.tolist() == transferred.var_names.tolist()
    assert selected.obs["reference_id"].tolist() == transferred.obs["reference_id"].tolist()
    assert selected.obs["spatial_id"].tolist() == transferred.obs["spatial_id"].tolist()


def test_preflight_rejects_incomplete_paired_axis_before_output_creation(tmp_path):
    path = make_case(tmp_path)
    protein = ad.read_h5ad(tmp_path / "protein.h5ad")
    protein = protein[protein.obs_names != "r3"].copy()
    protein.write_h5ad(tmp_path / "protein.h5ad")
    config = load_config(path)
    with pytest.raises(ContractError, match="paired protein modality lacks 1 reference identities"):
        inspect_run(config)
    assert not (tmp_path / "run").exists()


def test_preflight_rejects_duplicate_mapping_ids_before_output_creation(tmp_path):
    path = make_case(tmp_path)
    spatial = ad.read_h5ad(tmp_path / "spatial.h5ad")
    spatial.obs_names = ["duplicate", "duplicate"]
    spatial.write_h5ad(tmp_path / "spatial.h5ad")
    config = load_config(path)
    with pytest.raises(ContractError, match="spatial observations contains duplicate IDs"):
        inspect_run(config)
    assert not (tmp_path / "run").exists()


def test_frozen_spot_feature_split_flows_through_mapping_transfer_and_evaluation(tmp_path):
    path = make_case(tmp_path)
    spatial = ad.read_h5ad(tmp_path / "spatial.h5ad")
    reference = ad.read_h5ad(tmp_path / "reference.h5ad")
    split = {"split_id": "toy_rna_v1", "feature_seed": 4,
        "matching_features": ["g1", "g2"], "heldout_features": ["g3"]}
    for data, role in ((spatial, "mapping_input_spatial_rna"),
                       (reference, "mapping_input_reference_rna")):
        data.uns["spatialmapkit_feature_split"] = dict(split, role=role)
    spatial[:, ["g1", "g2"]].write_h5ad(tmp_path / "split_spatial.h5ad")
    reference[:, ["g1", "g2"]].write_h5ad(tmp_path / "split_reference.h5ad")
    paired = reference[:, ["g3"]].copy()
    paired.uns["spatialmapkit_feature_split"] = dict(split,
        role="paired_reference_rna_transfer_only")
    paired.write_h5ad(tmp_path / "paired_heldout.h5ad")
    observed = spatial[:, ["g3"]].copy()
    observed.uns["spatialmapkit_feature_split"] = dict(split,
        role="evaluator_only_spatial_rna")
    observed.write_h5ad(tmp_path / "observed_heldout.h5ad")
    config = json.loads(path.read_text())
    config.update(task="spot_capacity", spatial="split_spatial.h5ad", reference="split_reference.h5ad",
        capacities=[1, 1], capacity_source="image_estimate",
        paired_modalities={"rna": "paired_heldout.h5ad"}, output="split_run")
    path.write_text(json.dumps(config))

    result = execute(load_config(path))
    mapping = json.loads((tmp_path / "split_run/mapping.json").read_text())
    transferred = ad.read_h5ad(tmp_path / "split_run/transferred_rna.h5ad")
    assert result["status"] == "completed"
    assert mapping["provenance"]["feature_split"]["split_id"] == "toy_rna_v1"
    assert transferred.uns["spatialmapkit_transfer"]["feature_split_id"] == "toy_rna_v1"
    report = evaluate_modality(tmp_path / "split_run/transferred_rna.h5ad",
        tmp_path / "observed_heldout.h5ad", evidence="heldout_features")
    assert report["feature_split_id"] == "toy_rna_v1"
    assert report["feature_ids"] == ["g3"]


def test_truth_fields_rejected_before_any_run(tmp_path):
    path = make_case(tmp_path)
    config = json.loads(path.read_text())
    config["identity_truth"] = "secret.json"
    path.write_text(json.dumps(config))
    with pytest.raises(ContractError, match="forbidden"):
        load_config(path)
    assert not (tmp_path / "run").exists()


@pytest.mark.parametrize("installed_version", [None, "1.0.3"])
def test_optional_method_requires_its_pinned_runtime_before_inspection(
        tmp_path, monkeypatch, installed_version):
    path = make_case(tmp_path)
    config = json.loads(path.read_text())
    config.update(method="tangram", method_parameters={})
    path.write_text(json.dumps(config))

    def fake_version(package):
        assert package == "tangram-sc"
        if installed_version is None:
            from importlib.metadata import PackageNotFoundError
            raise PackageNotFoundError(package)
        return installed_version

    monkeypatch.setattr("spatialmapkit.workflow.version", fake_version)
    with pytest.raises(ContractError, match="requires tangram-sc==1.0.4"):
        load_config(path)
    assert not (tmp_path / "run").exists()


def test_preflight_blocks_budget_before_output_creation(tmp_path):
    path = make_case(tmp_path)
    config = load_config(path)
    config["budget"]["memory_gib"] = 0.001
    with pytest.raises(ResourceLimit):
        execute(config)
    assert not (tmp_path / "run").exists()


def test_preflight_reserves_half_of_currently_available_memory(tmp_path, monkeypatch):
    from types import SimpleNamespace
    monkeypatch.setattr("spatialmapkit.resources.psutil.virtual_memory",
                        lambda: SimpleNamespace(available=10 * 1024**3))
    with pytest.raises(ResourceLimit, match="half-available-memory reserve"):
        preflight(6 * 1024**3,
                  Budget(memory_gib=8, disk_gib=0.001, threads=1, timeout_seconds=60),
                  tmp_path)


def test_worker_rejects_unsupported_pearson_query_before_scoring(tmp_path):
    path = make_case(tmp_path)
    spatial = ad.read_h5ad(tmp_path / "spatial.h5ad")
    spatial.X[0, :] = 1
    spatial.write_h5ad(tmp_path / "spatial.h5ad")
    with pytest.raises(InfeasibleMapping, match="1 spatial cell has undefined pearson scores"):
        execute(load_config(path))
    assert (tmp_path / "run/failure.json").is_file()
    assert not (tmp_path / "run/mapping.json").exists()


def test_worker_rejects_too_few_supported_references_before_scoring(tmp_path):
    path = make_case(tmp_path)
    reference = ad.read_h5ad(tmp_path / "reference.h5ad")
    reference.X[0, :] = 1
    reference.X[1, :] = 2
    reference.write_h5ad(tmp_path / "reference.h5ad")
    with pytest.raises(InfeasibleMapping, match="only 1 reference cell has defined pearson scores"):
        execute(load_config(path))
    assert (tmp_path / "run/failure.json").is_file()
    assert not (tmp_path / "run/mapping.json").exists()


def test_tangram_rejects_zero_profile_query_before_native_method_runs(tmp_path, monkeypatch):
    provide_pinned_tangram_metadata(monkeypatch)
    path = make_case(tmp_path)
    spatial = ad.read_h5ad(tmp_path / "spatial.h5ad")
    spatial.X[0, :] = 0
    spatial.write_h5ad(tmp_path / "spatial.h5ad")
    config = json.loads(path.read_text())
    config.update(method="tangram", method_parameters={})
    path.write_text(json.dumps(config))

    with pytest.raises(InfeasibleMapping, match="1 spatial unit requiring assignment"):
        execute(load_config(path))
    failure = json.loads((tmp_path / "run/failure.json").read_text())
    assert "s1" in failure["message"]
    assert not (tmp_path / "run/mapping.json").exists()


def test_zero_capacity_spot_with_empty_profile_is_exempt_but_recorded(tmp_path):
    path = make_case(tmp_path)
    spatial = ad.read_h5ad(tmp_path / "spatial.h5ad")
    spatial.X[0, :] = 0
    spatial.write_h5ad(tmp_path / "spatial.h5ad")
    config = json.loads(path.read_text())
    config.update(task="spot_capacity", capacities=[0, 1], capacity_source="user", output="zero_capacity_run")
    path.write_text(json.dumps(config))

    result = execute(load_config(path))
    mapping = json.loads((tmp_path / "zero_capacity_run/mapping.json").read_text())
    assert result["status"] == "completed"
    assert [row["spatial_id"] for row in mapping["assignments"]] == ["s2"]
    assert mapping["provenance"]["input_profile_support"]["zero_capacity_spatial_rows_exempted"] == 1


def test_zero_profile_reference_rejected_before_native_method_runs(tmp_path, monkeypatch):
    provide_pinned_tangram_metadata(monkeypatch)
    path = make_case(tmp_path)
    reference = ad.read_h5ad(tmp_path / "reference.h5ad")
    reference.X[0, :] = 0
    reference.write_h5ad(tmp_path / "reference.h5ad")
    config = json.loads(path.read_text())
    config.update(method="tangram", method_parameters={})
    path.write_text(json.dumps(config))

    with pytest.raises(InfeasibleMapping, match="1 reference cell has no measured values"):
        execute(load_config(path))
    failure = json.loads((tmp_path / "run/failure.json").read_text())
    assert "r1" in failure["message"]
    assert not (tmp_path / "run/mapping.json").exists()


def test_sparse_zero_profile_rows_are_rejected_before_native_method_runs(tmp_path, monkeypatch):
    provide_pinned_tangram_metadata(monkeypatch)
    path = make_case(tmp_path)
    spatial = ad.read_h5ad(tmp_path / "spatial.h5ad")
    spatial.X = sparse.csr_matrix(spatial.X)
    spatial.X[0, :] = 0
    spatial.write_h5ad(tmp_path / "spatial.h5ad")
    reference = ad.read_h5ad(tmp_path / "reference.h5ad")
    reference.X = sparse.csr_matrix(reference.X)
    reference.write_h5ad(tmp_path / "reference.h5ad")
    config = json.loads(path.read_text())
    config.update(method="tangram", method_parameters={})
    path.write_text(json.dumps(config))

    with pytest.raises(InfeasibleMapping, match="1 spatial unit requiring assignment"):
        execute(load_config(path))
    failure = json.loads((tmp_path / "run/failure.json").read_text())
    assert "s1" in failure["message"]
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
                  capacities=[1, 2], capacity_source="image_estimate",
                  budget={"memory_gib": 4, "disk_gib": 0.001, "threads": 1,
                          "timeout_seconds": 60})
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


def test_cytospace_replacement_instances_transfer_repeated_source_measurements(tmp_path):
    path = make_case(tmp_path)
    instances = [
        {"instance_id": f"sampled-{index:08d}", "reference_id": source,
         "instance_index": index, "source_occurrence": occurrence}
        for index, (source, occurrence) in enumerate(
            [("r1", 1), ("r1", 2), ("r2", 1), ("r3", 1)])]
    rows = np.repeat([0, 1], len(instances))
    columns = np.tile(np.arange(len(instances)), 2)
    write_score_graph(tmp_path / "score_graph", row_indices=rows,
        column_indices=columns, scores=np.arange(8, dtype=float),
        spatial_ids=["s1", "s2"], reference_ids=["r1", "r2", "r3"],
        method_id="CytoSPACE", source_version="test", score_semantics="similarity",
        adaptation="test replacement instance axis", sampled_reference_instances=instances)
    config = json.loads(path.read_text())
    config.update(task="spot_capacity", method="native_score_graph", score_graph="score_graph",
        capacities=[2, 2], capacity_source="image_estimate",
        budget={"memory_gib": 4, "disk_gib": 0.001, "threads": 1, "timeout_seconds": 60})
    path.write_text(json.dumps(config))

    result = execute(load_config(path))
    mapping = json.loads((tmp_path / "run/mapping.json").read_text())
    protein = ad.read_h5ad(tmp_path / "run/transferred_protein.h5ad")
    assert result["status"] == "completed" and result["assignments"] == 4
    assert result["reference_replacement_count"] == 1
    assert len({row["reference_instance_id"] for row in mapping["assignments"]}) == 4
    assert [row["reference_id"] for row in mapping["assignments"]].count("r1") == 2
    expected_protein = {"r1": [10, 11], "r2": [20, 21], "r3": [30, 31]}
    np.testing.assert_array_equal(protein.X,
        [expected_protein[row["reference_id"]] for row in mapping["assignments"]])


def test_external_score_graph_allows_preprocessed_subset_of_frozen_features(tmp_path):
    path = make_case(tmp_path)
    spatial = ad.read_h5ad(tmp_path / "spatial.h5ad")
    reference = ad.read_h5ad(tmp_path / "reference.h5ad")
    holdout = {"operation": "spatial_feature_holdout_prepare", "schema_version": 1,
        "dataset_id": "tiny", "role": "mapping_input_spatial_training_features",
        "feature_seed": 1, "holdout_fraction": 0.25,
        "training_feature_ids": ["g1", "g2", "g3"], "heldout_feature_ids": ["g4"],
        "source_path": "frozen.json", "mapping_input_forbidden": False}
    spatial.uns["spatialmapkit_feature_holdout"] = holdout
    reference.uns["spatialmapkit_feature_holdout"] = holdout
    spatial.write_h5ad(tmp_path / "spatial.h5ad")
    reference.write_h5ad(tmp_path / "reference.h5ad")
    write_score_graph(tmp_path / "score_graph", row_indices=[0, 0, 1, 1],
        column_indices=[0, 1, 1, 2], scores=[8, 7, 6, 9],
        spatial_ids=["s1", "s2"], reference_ids=["r1", "r2", "r3"],
        feature_ids=["g1", "g3"], method_id="external_subset_test", source_version="1.0",
        score_semantics="similarity", adaptation="native preprocessing dropped an all-zero mapping feature")
    config = json.loads(path.read_text())
    config.update(task="spot_capacity", method="native_score_graph", score_graph="score_graph",
        capacities=[1, 2], capacity_source="image_estimate",
        budget={"memory_gib": 4, "disk_gib": 0.001, "threads": 1, "timeout_seconds": 60})
    path.write_text(json.dumps(config))

    result = execute(load_config(path))
    mapping = json.loads((tmp_path / "run/mapping.json").read_text())
    graph_features = mapping["provenance"]["native_score_manifest"]["feature_ids"]
    assert result["status"] == "completed" and result["assignments"] == 3
    assert graph_features == ["g1", "g3"]
    assert set(graph_features).issubset(holdout["training_feature_ids"])


def test_native_score_graph_inspection_counts_capacity_expanded_edges(tmp_path):
    path = make_case(tmp_path)
    write_score_graph(tmp_path / "score_graph", row_indices=[0, 0, 0, 1, 1, 1],
        column_indices=[0, 1, 2, 0, 1, 2], scores=[8, 7, 1, 4, 6, 9],
        spatial_ids=["s1", "s2"], reference_ids=["r1", "r2", "r3"],
        method_id="external_capacity_test", source_version="1.0", score_semantics="transport",
        adaptation="none", environment={"python": "test"})
    config = json.loads(path.read_text())
    config.update(task="spot_capacity", method="native_score_graph", score_graph="score_graph",
                  capacities=[1, 2], capacity_source="image_estimate",
                  budget={"memory_gib": 8, "disk_gib": 0.001, "threads": 1,
                          "timeout_seconds": 60})
    path.write_text(json.dumps(config))

    loaded = load_config(path)
    inspection = inspect_run(loaded)
    assert inspection["score_graph_edge_count"] == 6
    assert inspection["expanded_assignment_edges"] == 9
    with zipfile.ZipFile(tmp_path / "score_graph/edges.npz") as archive:
        edge_bytes = sum(item.file_size for item in archive.infolist())
    storage = [matrix_storage(loaded[key]) for key in ("spatial", "reference")]
    spatial_count = storage[0]["shape"][0]
    reference_count = storage[1]["shape"][0]
    expected = (sum(item["working_bytes"] for item in storage) + edge_bytes
        + 6 * 32 + 9 * 160 + (spatial_count + reference_count) * 512
        + 2 * 1024**3)
    for paired_path in loaded.get("paired_modalities", {}).values():
        paired_storage = matrix_storage(paired_path)
        _, columns = paired_storage["shape"]
        selected = sum(loaded["capacities"])
        expected += (paired_storage["working_bytes"]
                     + min(paired_storage["stored_entries"], selected * columns) * 32)
    assert inspection["estimated_working_bytes"] == expected
    assert inspection["estimated_working_bytes"] < 8 * 1024**3


def test_synthetic_spot_example_runs_and_fills_only_declared_capacities(tmp_path):
    from spatialmapkit.examples import create_spot_example

    created = create_spot_example(tmp_path / "spot_example")
    config = load_config(Path(created["config"]))
    result = execute(config)
    mapping = json.loads((tmp_path / "spot_example/run_cosine/mapping.json").read_text())
    assigned = {spot: sum(row["spatial_id"] == spot for row in mapping["assignments"])
                for spot in ("spot:0", "spot:1", "spot:2")}
    assert result["status"] == "completed" and result["assignments"] == 3
    assert assigned == {"spot:0": 2, "spot:1": 0, "spot:2": 1}
    assert len({row["reference_id"] for row in mapping["assignments"]}) == 3
    assert mapping["provenance"]["capacity_source"] == "user"
    assert not (tmp_path / "spot_example/identity_truth.json").exists()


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


@pytest.mark.parametrize("source", ["synthetic_fixture", "benchmark_truth", []])
def test_spot_capacity_rejects_unsupported_source_during_config_load(tmp_path, source):
    path = make_case(tmp_path)
    config = json.loads(path.read_text())
    config.update(task="spot_capacity", capacities=[1, 1], capacity_source=source)
    path.write_text(json.dumps(config))

    message = "benchmark truth capacities are forbidden" if source == "benchmark_truth" else "unsupported capacity source"
    with pytest.raises(ContractError, match=message):
        load_config(path)
    assert not (tmp_path / "run").exists()


def test_spot_capacity_csv_rejects_unsupported_source_during_config_load(tmp_path):
    path = make_case(tmp_path)
    capacity_file = tmp_path / "spot_capacity.csv"
    capacity_file.write_text(
        "dataset_id,slice_id,split_id,spot_id,cell_count,capacity_source,mean_cell_numbers,pipeline_version\n"
        "toy,A1,all,s1,1,synthetic_fixture,1,fixture-v1\n"
        "toy,A1,all,s2,1,synthetic_fixture,1,fixture-v1\n", encoding="utf-8")
    config = json.loads(path.read_text())
    config.update(task="spot_capacity", capacity_file="spot_capacity.csv",
        capacity_dataset_id="toy", capacity_slice_id="A1", capacity_split_id="all")
    path.write_text(json.dumps(config))

    with pytest.raises(ContractError, match="unsupported capacity source"):
        load_config(path)
    assert not (tmp_path / "run").exists()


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
