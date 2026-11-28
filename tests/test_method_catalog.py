import json

from spatialmapkit.api import list_methods


def test_tangram_catalog_exposes_measured_resource_and_limiting_evidence():
    methods = {item["id"]: item for item in list_methods()["methods"]}
    tangram = methods["tangram"]
    assert tangram["status"] == "experimental_adapter"
    assert tangram["qualification"] == "case_specific_measured_rna_only"
    assert tangram["eligibility_by_task"]["cell_unique"] == "qualified_case_specific"
    assert tangram["eligibility_by_task"]["spot_capacity"] == "experimental"
    assert tangram["recommended_best"] is False
    run = next(item for item in tangram["resource_evidence"]
               if item["dataset_id"] == "M068_animal12_animal_held_out")
    assert run["epochs"] == 1000
    assert run["query_cells"] == 5787
    assert run["reference_cells"] == 14284
    assert run["supervisor_wall_seconds"] == 6437.66
    evaluation = next(item for item in tangram["auxiliary_evaluation_evidence"]
                      if item["dataset_id"] == "M068_animal12_animal_held_out")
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
    assert "no identity accuracy" in evaluation["claim"]
    datasets = {item["id"]: item for item in list_datasets()["datasets"]}
    dataset = datasets["stomics_a02677b5_protein_subquery_v1"]
    assert dataset["identity_truth"] is False
    assert dataset["spatial_protein_truth"] == "evaluator-only measured spatial panel"
    assert "mapping provenance is dirty" in dataset["limitations"]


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
    assert swot["scale_screen"]["pairwise_intermediate_entries"] == 5662713001
    assert swot["scale_screen"]["estimated_working_bytes"] > 48 * 1024**3
    assert swot["scale_screen"]["feasible_under_comparison_budget"] is False
    assert swot["scale_screen"]["candidate_run_budget_gib"] == 160
    assert swot["scale_screen"]["feasible_under_candidate_run_budget"] is True
    assert "no independent identity" in " ".join(swot["limitations"])


def test_qualified_celloc_route_is_discoverable_with_case_limits_and_workflow_assets():
    catalog = list_methods()
    candidates = {item["id"]: item for item in catalog["external_method_candidates"]}
    celloc = candidates["Celloc"]
    assert celloc["status"] == "qualified_case_specific_external_route"
    assert celloc["qualification"] == "qualified_case_specific_measured_rna_recovery"
    assert celloc["task"] == "spot_capacity"
    assert celloc["supported_route"] == "native_score_graph"
    assert celloc["can_execute_from_core_config"] is False
    assert celloc["recommended"] is False
    assert celloc["license"] == "MIT"
    assert celloc["adapter"] == "examples/method_plugin/celloc_external.py"
    assert celloc["producer_config"] == (
        "examples/benchmark/dbitplus_spot_rna_holdout_celloc_pca_retry1.json")
    assert celloc["environment_lock"] == "environments/celloc-linux-py39.lock"
    assert celloc["successful_mapping_budget"] == {
        "threads": 4, "memory_gib": 192, "timeout_seconds": 86400}
    assert celloc["resource_evidence"]["mapping_sampled_peak_tree_rss_bytes"] == 172289798144
    assert celloc["case_evidence"]["common_defined_features"] == 1867
    assert celloc["case_evidence"]["mean_pearson"] == 0.013228
    assert celloc["case_evidence"]["query_bootstrap_95_interval"] == [0.009341, 0.017867]
    assert "not cell identity accuracy" in celloc["case_evidence"]["claim"]
    assert any("64-GiB and 96-GiB" in item for item in celloc["limitations"])
    assert catalog["qualification_legend"]["qualified_case_specific_external_route"].startswith(
        "A pinned external producer")


def test_simo_and_spatrio_source_review_candidates_are_visible_but_ineligible():
    catalog = list_methods()
    candidates = {item["id"]: item for item in catalog["external_method_candidates"]}
    for method_id, version, license_name in (("SIMO", "v1.0.0", "GPL-3.0"),
                                             ("SpaTrio", "v1.0.0", "GPL-3.0")):
        candidate = candidates[method_id]
        assert candidate["status"] == "source_review_candidate"
        assert candidate["qualification"] == "source_review_only"
        assert candidate["task"] == "spot_capacity"
        assert candidate["source_version"] == version
        assert candidate["license"] == license_name
        assert candidate["can_execute_from_core_config"] is False
        assert candidate["recommended"] is False
        assert candidate["resource_evidence"] is None
    assert candidates["SIMO"]["source_commit"] == "31770d9d59e42e293674be6ff87f8e392b50769c"
    assert candidates["SIMO"]["environment_lock"] == "environments/simo-linux-py39.lock"
    assert candidates["SIMO"]["runtime_status"].startswith("official source imports")
    assert candidates["SpaTrio"]["source_revision"] == "release commit 65b6a88"
    assert candidates["SpaTrio"]["environment_lock"] is None
    assert "dense transport" in " ".join(candidates["SpaTrio"]["limitations"])


def test_cytospace_prototype_is_discoverable_without_implied_qualification():
    catalog = list_methods()
    candidates = {item["id"]: item for item in catalog["external_method_candidates"]}
    cytospace = candidates["CytoSPACE"]
    assert cytospace["status"] == "experimental_external_producer_prototype"
    assert cytospace["task"] == "spot_capacity"
    assert cytospace["supported_route"] == "native_score_graph"
    assert cytospace["can_execute_from_core_config"] is False
    assert cytospace["recommended"] is False
    assert cytospace["source_commit"] == "6dfc9bd37d8c52697d86d4affd144a427619c81a"
    assert cytospace["environment_lock"] == "environments/cytospace-v1.1.0.yml"
    assert cytospace["resource_evidence"] is None
    assert cytospace["evidence_level"] == "adapter_contract_tests_and_python_import_compatibility_only"
    assert "Seurat runtime installation and full upstream integration remain unverified" in cytospace["runtime_status"]
    assert "combined Seurat R runtime has not been installed" in " ".join(cytospace["limitations"])
    assert "reuses observed source cells only when requested instances exceed the available cells" in " ".join(cytospace["limitations"])
    assert "rejects duplicate selected references" not in " ".join(cytospace["limitations"])
    assert "nonprofit organization" in cytospace["license"]
    assert "commercial entities" in cytospace["license"]
    assert "no upstream integration" in catalog["qualification_legend"][cytospace["status"]]


def test_celink_candidate_uses_external_benchmark_only_for_review_order():
    catalog = list_methods()
    candidates = {item["id"]: item for item in catalog["external_method_candidates"]}
    celink = candidates["CelLink"]
    assert celink["status"] == "experimental_external_producer_prototype"
    assert celink["qualification"] == "prototype_only"
    assert celink["task"] == "spot_capacity"
    assert celink["can_execute_from_core_config"] is False
    assert celink["recommended"] is False
    assert celink["source_version"] == "cellink-luo==0.1.5"
    assert celink["environment_lock"] == "environments/celink-linux-py312.lock"
    assert celink["candidate_selection_evidence"]["CAROTID_P1"] == {
        "ari": 0.264447, "rank": "1/4"}
    assert celink["candidate_selection_evidence"]["CAROTID_P3"] == {
        "ari": 0.301643, "rank": "2/4"}
    assert celink["resource_evidence"] is None
    assert "static estimate" in " ".join(celink["limitations"])


def test_slidetags_method_evidence_is_visible_with_subset_and_claim_limits():
    methods = {item["id"]: item for item in list_methods()["methods"]}
    dataset_id = "slidetags_melanoma_espatial_subset_664"

    pearson = methods["pearson"]
    pearson_run = next(item for item in pearson["resource_evidence"]
                       if item["dataset_id"] == dataset_id)
    assert pearson_run["query_cells"] == 664
    assert pearson_run["reference_cells"] == 1328
    assert pearson_run["source_commit"] == "469a8e955abc4732694fded034b88d251cf97385"
    assert pearson["recommended_best"] is False
    pearson_result = next(item for item in pearson["auxiliary_evaluation_evidence"]
                          if item["dataset_id"] == dataset_id)
    assert pearson_result["paired_atac"]["mean_detection_auroc"] == 0.51362
    assert "five-category subset" in pearson_result["claim"]

    tangram = methods["tangram"]
    tangram_run = next(item for item in tangram["resource_evidence"]
                       if item["dataset_id"] == dataset_id)
    assert tangram_run["source_version"] == "tangram-sc 1.0.4"
    assert tangram_run["adaptation"].endswith("exact unique decoder")
    tangram_result = next(item for item in tangram["auxiliary_evaluation_evidence"]
                          if item["dataset_id"] == dataset_id)
    assert tangram_result["paired_atac"]["mean_detection_auroc"] == 0.49939
    assert "no direct identity" in tangram_result["claim"]

    scvi = methods["scvi_latent"]
    assert scvi["qualification"] == "case_specific_measured_rna_only"
    assert scvi["eligibility_by_task"]["cell_unique"] == "qualified_case_specific"
    scvi_run = next(item for item in scvi["resource_evidence"]
                    if item["dataset_id"] == dataset_id)
    assert scvi_run["epochs"] == 200
    assert scvi_run["supervisor_wall_seconds"] == 3515.59
    scvi_result = next(item for item in scvi["auxiliary_evaluation_evidence"]
                       if item["dataset_id"] == dataset_id)
    assert scvi_result["paired_atac"]["mean_detection_auroc"] == 0.51317
    assert "does not support a method recommendation" in scvi_result["claim"]
    strict_case = scvi["case_evidence_by_task"]["cell_unique"][0]
    assert strict_case["case_id"] == "strict_run3_rna_holdout_20261117"
    assert strict_case["method_defined_features"] == 4398
    assert strict_case["mean_pearson_common_features"] == 0.18202725040557835
    assert strict_case["empirical_upper_tail_p"] == 0.01
    assert strict_case["qualification"] == "qualified_case_specific_measured_rna_recovery"
    assert "selection manifest are unresolved" in strict_case["source_processing_limit"]
    assert "not identity accuracy" in strict_case["claim"]
    strict_run = next(item for item in scvi["resource_evidence"]
                      if item.get("case_id") == "strict_run3_rna_holdout_20261117")
    assert strict_run["source_commit"] == "f73892f0656bd59fb893bf9333f85e8a73fb76ff"
    assert strict_run["worktree_dirty"] is True
    assert "mapping path unchanged" in strict_run["dirty_scope"]
    assert strict_run["sampled_peak_tree_rss_bytes"] == 2066452480


def test_slidetags_method_evidence_matches_across_python_cli_and_mcp():
    from contextlib import redirect_stdout
    from io import StringIO
    from pathlib import Path

    from spatialmapkit.cli import main
    from spatialmapkit.mcp_server import MappingTools

    python_catalog = list_methods()
    mcp_catalog = MappingTools(Path.cwd()).call("list_methods", {})
    output = StringIO()
    with redirect_stdout(output):
        main(["methods"])
    cli_catalog = json.loads(output.getvalue())

    dataset_id = "slidetags_melanoma_espatial_subset_664"
    assert mcp_catalog == python_catalog == cli_catalog
    for method in python_catalog["methods"]:
        profiles = [item for item in method.get("resource_evidence", [])
                    if item.get("dataset_id") == dataset_id]
        if method["id"] in {"pearson", "tangram", "scvi_latent"}:
            assert len(profiles) == (2 if method["id"] == "scvi_latent" else 1)
