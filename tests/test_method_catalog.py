from spatialmapkit.api import list_methods


def test_tangram_catalog_exposes_measured_resource_and_limiting_evidence():
    methods = {item["id"]: item for item in list_methods()["methods"]}
    tangram = methods["tangram"]
    assert tangram["status"] == "experimental_adapter"
    assert tangram["recommended_best"] is False
    run = next(item for item in tangram["resource_evidence"]
               if item["dataset_id"] == "M068_animal12_animal_held_out")
    assert run["epochs"] == 1000
    assert run["query_cells"] == 5787
    assert run["reference_cells"] == 14284
    assert run["supervisor_wall_seconds"] == 6437.66
    evaluation = tangram["auxiliary_evaluation_evidence"][0]
    assert evaluation["label_source_independence"] == "unknown"
    assert evaluation["common_query_cells"] == 5787
    assert evaluation["value"] < evaluation["same_domain_comparators"]["pearson"]
    assert evaluation["value"] < evaluation["same_domain_comparators"]["cosine"]


def test_a02677b5_is_exposed_as_exploratory_paired_protein_evidence():
    from spatialmapkit.api import list_datasets
    methods = {item["id"]: item for item in list_methods()["methods"]}
    tangram = methods["tangram"]
    assert tangram["status"] == "experimental_adapter"
    assert tangram["recommended_best"] is False
    run = next(item for item in tangram["resource_evidence"] if item["dataset_id"] == "stomics_a02677b5_protein_subquery_v1")
    assert run["query_cells"] == 10000 and run["reference_cells"] == 34581 and run["worktree_dirty"] is True
    evaluation = next(item for item in tangram["auxiliary_evaluation_evidence"] if item["dataset_id"] == "stomics_a02677b5_protein_subquery_v1")
    assert evaluation["evaluable_bins"] == 82 and evaluation["features"] == 37
    assert evaluation["value"] < evaluation["same_domain_comparators"]["random_unique_seed_20261114"]
    assert "not identity accuracy" in evaluation["claim"]
    datasets = {item["id"]: item for item in list_datasets()["datasets"]}
    dataset = datasets["stomics_a02677b5_protein_subquery_v1"]
    assert dataset["identity_truth"] is False
    assert dataset["spatial_protein_truth"] == "evaluator-only measured spatial panel"
    assert "dirty worktree" in dataset["limitations"]


def test_swot_is_visible_as_an_unqualified_external_candidate():
    catalog = list_methods()
    candidates = {item["id"]: item for item in catalog["external_method_candidates"]}
    swot = candidates["SWOTscsm"]
    assert swot["status"] == "experimental_external_producer"
    assert swot["task"] == "spot_capacity"
    assert swot["supported_route"] == "native_score_graph"
    assert swot["can_execute_from_core_config"] is False
    assert swot["recommended"] is False
    assert swot["resource_evidence"]["positive_native_edges"] == 535608
    assert "no independent identity" in " ".join(swot["limitations"])
