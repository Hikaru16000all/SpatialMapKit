import io
import json
import sys

import pytest

from spatialmapkit.errors import ContractError
from spatialmapkit import list_platforms
from spatialmapkit.api import list_datasets, list_methods, list_tasks
from spatialmapkit.cli import main as cli_main
from spatialmapkit.mcp_server import MappingTools, serve
from spatialmapkit.operations import OPERATIONS
from spatialmapkit.registry import audit_dataset_paths


def test_protocol_handshake_and_tools(tmp_path):
    requests = [
        {"jsonrpc": "2.0", "id": 1, "method": "initialize", "params": {"protocolVersion": "2025-06-18"}},
        {"jsonrpc": "2.0", "method": "notifications/initialized"},
        {"jsonrpc": "2.0", "id": 2, "method": "tools/list"},
        {"jsonrpc": "2.0", "id": 3, "method": "tools/call", "params": {"name": "list_methods", "arguments": {}}},
        {"jsonrpc": "2.0", "id": 4, "method": "tools/call", "params": {"name": "list_platforms", "arguments": {}}},
        {"jsonrpc": "2.0", "id": 5, "method": "tools/call", "params": {"name": "get_run_status", "arguments": {"run_directory": "../outside"}}},
    ]
    output = io.StringIO()
    serve(tmp_path, source=io.StringIO("\n".join(map(json.dumps, requests))), sink=output)
    responses = [json.loads(line) for line in output.getvalue().splitlines()]
    assert len(responses) == 5
    assert responses[0]["result"]["serverInfo"]["name"] == "spatialmapkit"
    assert {tool["name"] for tool in responses[1]["result"]["tools"]} == {
        "python_interface", "list_datasets", "list_tasks", "list_methods", "list_platforms", "inspect_mapping", "run_mapping",
        "get_run_status", "submit_mapping", "get_job_status", "inspect_operation", "submit_operation"}
    assert all(tool["outputSchema"] == {"type": "object", "additionalProperties": True}
               for tool in responses[1]["result"]["tools"])
    assert responses[2]["result"]["isError"] is False
    methods = json.loads(responses[2]["result"]["content"][0]["text"])
    assert responses[2]["result"]["structuredContent"] == methods
    platforms = json.loads(responses[3]["result"]["content"][0]["text"])
    assert responses[3]["result"]["isError"] is False
    assert responses[3]["result"]["structuredContent"] == platforms
    assert responses[4]["result"]["isError"] is True
    assert "escapes" in responses[4]["result"]["content"][0]["text"]


def test_stdio_reconfigures_windows_codepage_to_utf8(tmp_path, monkeypatch):
    requests = [
        {"jsonrpc": "2.0", "id": 1, "method": "initialize", "params": {"protocolVersion": "2025-06-18"}},
        {"jsonrpc": "2.0", "id": 2, "method": "tools/call", "params": {"name": "list_platforms", "arguments": {}}},
    ]
    source = io.TextIOWrapper(io.BytesIO(("\n".join(map(json.dumps, requests)) + "\n").encode()), encoding="gbk")
    target = io.BytesIO()
    sink = io.TextIOWrapper(target, encoding="gbk", write_through=True)
    monkeypatch.setattr(sys, "stdin", source)
    monkeypatch.setattr(sys, "stdout", sink)

    serve(tmp_path)

    assert "×" in target.getvalue().decode("utf-8")


def test_mcp_rejects_path_escape_and_unknown_arguments(tmp_path):
    api = MappingTools(tmp_path)
    with pytest.raises(ContractError, match="escapes"):
        api.confined("../outside")
    with pytest.raises(ContractError, match="schema"):
        api.call("list_methods", {"shell": "anything"})


def test_mcp_python_interface_returns_shared_api_and_registered_operations(tmp_path):
    result = MappingTools(tmp_path).call("python_interface", {})

    assert result["module"] == "spatialmapkit.api"
    assert set(result["functions"]) == {"inspect_operation", "run_operation", "submit_operation"}
    assert result["registered_operations"] == list(OPERATIONS)


def test_mcp_inspection_rejects_missing_optional_method_runtime(tmp_path, monkeypatch):
    import spatialmapkit.workflow as workflow_module
    from spatialmapkit.examples import create_example

    create_example(tmp_path / "cell")
    config_path = tmp_path / "cell/mapping.json"
    config = json.loads(config_path.read_text())
    config.update(method="tangram", method_parameters={})
    config_path.write_text(json.dumps(config))

    def missing_tangram(package):
        assert package == "tangram-sc"
        from importlib.metadata import PackageNotFoundError
        raise PackageNotFoundError(package)

    monkeypatch.setattr(workflow_module, "version", missing_tangram)
    api = MappingTools(tmp_path)
    with pytest.raises(ContractError, match="requires tangram-sc==1.0.4"):
        api.call("inspect_mapping", {"config_path": "cell/mapping.json"})
    assert not (tmp_path / "cell/run_tangram").exists()


def test_result_alone_is_not_supervisor_verified_success(tmp_path):
    run = tmp_path / "run"
    run.mkdir()
    (run / "result.json").write_text('{"status":"completed"}')
    api = MappingTools(tmp_path)
    assert api.call("get_run_status", {"run_directory": "run"})["state"] == "worker_completed_supervisor_unverified"
    (run / "resource_usage.json").write_text('{"worker_exit_code":0,"termination_reason":null}')
    assert api.call("get_run_status", {"run_directory": "run"})["state"] == "completed"
    (run / "visual_review.json").write_text('{"decision":"failed","review_type":"qualitative_visual","accuracy_estimate":null}')
    reviewed = api.call("get_run_status", {"run_directory": "run"})
    assert reviewed["state"] == "completed"
    assert reviewed["visual_review.json"]["decision"] == "failed"


def test_method_catalog_exposes_qualification_and_task_requirements():
    catalog = list_methods()
    methods = {item["id"]: item for item in catalog["methods"]}
    assert set(methods) == {"scvi_latent", "native_score_graph", "pearson", "cosine", "tangram"}
    assert methods["scvi_latent"]["environment_locks"]["linux"] == (
        "environments/scvi-mcp-linux-py312.lock")
    assert methods["tangram"]["environment_locks"]["linux"] == (
        "environments/tangram-mcp-linux-py312.lock")
    for item in methods.values():
        assert item["qualification"]
        assert item["evidence_level"]
        assert item["input_requirements"]
        assert set(item["eligibility_by_task"]) == {"cell_unique", "spot_capacity"}
        assert item["recommended_best"] is False
    assert methods["scvi_latent"]["eligibility_by_task"]["spot_capacity"] == "unsupported"
    assert methods["pearson"]["qualification"] == "comparator_only"
    assert methods["cosine"]["qualification"] == "comparator_only"
    assert methods["native_score_graph"]["qualification"] == "interchange_only"
    assert "named task" in catalog["qualification_legend"]["qualified_case_specific"]
    assert catalog["formal_recommendation_evidence"].endswith("no formal recommendation")


def test_platform_catalog_is_consistent_across_python_cli_and_mcp(capsys):
    python_catalog = list_platforms()
    assert {platform["id"] for platform in python_catalog["platforms"]} == {
        "visium", "visium_hd", "stereoseq", "xenium", "cosmx", "merfish_merscope"}
    assert python_catalog["version_policy"] == (
        "A caller-declared export_version is provenance, not proof of reader compatibility.")
    combined_assay = next(platform for platform in python_catalog["platforms"]
                          if platform["id"] == "merfish_merscope")
    assert combined_assay["qualification_state"] == "qualified_named_profile"
    assert combined_assay["qualified_profiles"][0]["profile_id"] == "gsm9613077_vizualizer_2_3_cell_tables"
    assert "no boundaries, transcripts, masks, or images" in combined_assay["qualified_profiles"][0]["scope"]
    assert {profile["subplatform"] for profile in combined_assay["limited_profiles"]} == {
        "MERFISH", "MERSCOPE"}
    assert {profile["profile_id"] for profile in combined_assay["limited_profiles"]} == {
        "allen_m067_cell_by_gene_csv", "jeffries_4320_region0_cellpose_polygons",
        "gsm8253800_cell_tables"}
    dataset = next(item for item in list_datasets()["datasets"]
                   if item["id"] == "gse325769_gsm9613077_merscope_v23_cell_tables")
    assert dataset["availability"] == "existing_gs150"
    assert "table-only adapter" in dataset["limitations"]
    visium_hd = next(platform for platform in python_catalog["platforms"] if platform["id"] == "visium_hd")
    assert visium_hd["qualification_state"] == "qualified_named_profile_with_bounded_reconstruction"
    spatch_profile = next(profile for profile in visium_hd["qualified_profiles"]
                          if profile["export_version"] == "Space Ranger 3.0.0")
    assert "tile-level workflow only" in spatch_profile["scope"]
    assert "no model-image duplicate search" in spatch_profile["scope"]
    cosmx = next(platform for platform in python_catalog["platforms"] if platform["id"] == "cosmx")
    assert cosmx["qualification_state"] == "qualified_named_profile"
    assert cosmx["qualified_profiles"][0]["export_version"] == "CosMx Beta12 dev20230404114719"
    assert cosmx["qualified_profiles"][0]["scope"].startswith("one raw-call FOV with 53 cells")
    gse346380_profile = next(profile for profile in cosmx["qualified_profiles"]
                             if profile.get("profile_id") == "gse346380_la_hlt_cosmx_cell_table")
    assert "no images, transcripts, masks or polygons" in gse346380_profile["scope"]
    assert "F1_6 and F2_1" in cosmx["limited_profiles"][0]["export_version"]
    gse346380_dataset = next(item for item in list_datasets()["datasets"]
                             if item["id"] == "gse346380_cosmx_cell_table_format_audit")
    assert gse346380_dataset["availability"] == "existing_gs150"
    assert gse346380_dataset["use"] == ["platform_import", "cell_table_format_validation"]
    assert gse346380_dataset["inputs"]["import_config"] == "examples/platforms/gse346380_cosmx_cell_table.json"
    assert "no matched reference or mapping eligibility" in gse346380_dataset["limitations"]

    assert cli_main(["platforms"]) == 0
    cli_catalog = json.loads(capsys.readouterr().out)
    assert cli_catalog == python_catalog

    mcp_catalog = MappingTools(".").call("list_platforms", {})
    assert mcp_catalog == python_catalog


def test_dataset_catalog_reports_current_cellscape_cd56_evidence(capsys):
    python_catalog = list_datasets()
    dataset = next(item for item in python_catalog["datasets"]
                   if item["id"] == "gse308167_gsm9239734_dbitplus_spot_capacity_v1")
    limitations = dataset["limitations"]
    assert "source table and paper's mxIF cytotoxicity analysis both include CD56" in limitations
    assert "supplementary panel inventory, antibody identity, and processed-value lineage remain unresolved" in limitations
    assert "CD56 is present in the cell table but absent from the published 30-marker panel list" not in limitations

    assert cli_main(["datasets"]) == 0
    assert json.loads(capsys.readouterr().out) == python_catalog
    assert MappingTools(".").call("list_datasets", {}) == python_catalog


def test_dataset_catalog_exposes_unadmitted_spatial_citeseq_candidate():
    catalog = list_datasets()
    dataset = next(item for item in catalog["datasets"]
                   if item["id"] == "gse213264_human_tonsil_spatial_citeseq_candidate")
    assert dataset["availability"] == "existing_gs150"
    assert dataset["identity_truth"] is False
    assert dataset["capacity_truth"] is False
    assert dataset["qualification"] == "unadmitted_candidate_not_for_recommendation"
    assert "25-micrometre pixel pitch" in dataset["evidence"]
    assert "image-to-GEO transform" in dataset["limitations"]
    assert "12 donor-identified paired GEX/CSP GEMs" in dataset["evidence"]
    assert "39,656 barcodes" in dataset["evidence"]
    assert "282 named spatial features" in dataset["evidence"]
    assert "171 non-control target-linked features" in dataset["evidence"]
    assert "648,922 total counts" in dataset["evidence"]
    assert "no source-derived integer capacities" in dataset["limitations"]
    assert "spot_capacity acceptance" in dataset["limitations"]
    assert dataset["inputs"]["paired_reference_archive"].endswith("CITE-seq.zip")
    assert dataset["inputs"]["spatial_antibody_supplement"].endswith(
        "spatial_cite_antibody_supplement.xlsx"
    )
    assert "HUMAN_273 but contains 282 rows" in dataset["limitations"]


def test_dataset_catalog_exposes_unadmitted_spatialmux_atac_candidate():
    catalog = list_datasets()
    dataset = next(item for item in catalog["datasets"]
                   if item["id"] == "spatialmux_5m_eae_mouse_brain_atac_candidate")
    assert dataset["availability"] == "existing_gs150"
    assert dataset["qualification"] == "unadmitted_candidate_not_for_recommendation"
    assert dataset["identity_truth"] is False
    assert "10000_of_10000" in dataset["evidence"]
    assert "no SpatialMapKit mapping or ATAC recovery score" in dataset["limitations"]
    assert "paired single-cell RNA+ATAC reference remain open" in dataset["limitations"]
    assert dataset["inputs"]["atac_fragments"].endswith(
        "GSM8494157_5M_20um_ATAC.fragments.tsv.gz")
    assert dataset["inputs"]["rna_archive"].endswith("GSM8494158_5M_20um_RNA.tar.gz")


def test_dataset_catalog_exposes_bounded_xenium_protein_candidate():
    catalog = list_datasets()
    dataset = next(item for item in catalog["datasets"]
                   if item["id"] == "xenium_rcc_protein_spatial_cell_holdout_1pct_v1")
    assert dataset["availability"] == "existing_gs150_source_only"
    assert dataset["identity_truth"] is False
    assert dataset["qualification"] == "unadmitted_candidate_not_for_recommendation"
    assert dataset["inputs"]["source_hdf5"].endswith("cell_feature_matrix.h5")
    assert dataset["inputs"]["cells_csv"].endswith("cells.csv.gz")
    assert "1_percent_holdout_prepared_through_registered_operation" in dataset["evidence"]
    assert "local_preparation_preflight_passed" in dataset["evidence"]
    assert "871.95 GiB" in dataset["limitations"]
    assert "fresh remote preflight" in dataset["limitations"]


def test_spatial_citeseq_candidate_path_audit_checks_registered_files(tmp_path):
    dataset = next(item for item in list_datasets()["datasets"]
                   if item["id"] == "gse213264_human_tonsil_spatial_citeseq_candidate")
    assert dataset["inputs"]["rna_source_audit"].endswith("rna_audit_v1/result.json")
    assert dataset["inputs"]["staged_protein"].endswith("tonsil_protein_stage_clean_v1/spatial.h5ad")
    assert dataset["inputs"]["protein_source_audit"].endswith("tonsil_protein_audit_clean_v1/result.json")
    assert "clean commit 7dbf60e" in dataset["evidence"]
    for relative_path in dataset["inputs"].values():
        path = tmp_path / relative_path
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text("{}", encoding="utf-8")

    result = audit_dataset_paths(dataset["id"], tmp_path, project_root=tmp_path)
    assert result["state"] == "registered_paths_present"
    assert all(item["state"] == "present" for item in result["checked_inputs"].values())
    assert result["filesystem_scan"] is False
    assert result["content_read"] is False


def test_dataset_catalog_returns_isolated_nested_records():
    first = list_datasets()
    record = next(item for item in first["datasets"]
                  if item["id"] == "stomics_a02677b5_protein_subquery_v1")
    record["use"].append("caller_mutation")
    record["inputs"]["caller_mutation"] = "unexpected"

    second = list_datasets()
    clean = next(item for item in second["datasets"]
                 if item["id"] == "stomics_a02677b5_protein_subquery_v1")
    assert "caller_mutation" not in clean["use"]
    assert "caller_mutation" not in clean["inputs"]


def test_method_task_and_platform_catalogs_return_isolated_nested_records():
    methods = list_methods()
    scvi = next(item for item in methods["methods"] if item["id"] == "scvi_latent")
    scvi["eligibility_by_task"]["cell_unique"] = "caller_mutation"
    fresh_scvi = next(item for item in list_methods()["methods"]
                      if item["id"] == "scvi_latent")
    assert fresh_scvi["eligibility_by_task"]["cell_unique"] == "qualified_case_specific"

    tasks = list_tasks()
    cell_task = next(item for item in tasks["tasks"] if item["id"] == "cell_unique")
    cell_task["auxiliary_evaluation"].append("caller_mutation")
    fresh_task = next(item for item in list_tasks()["tasks"]
                      if item["id"] == "cell_unique")
    assert "caller_mutation" not in fresh_task["auxiliary_evaluation"]

    platforms = list_platforms()
    visium = next(item for item in platforms["platforms"] if item["id"] == "visium")
    visium["qualified_profiles"][0]["input_layers"].append("caller_mutation")
    fresh_visium = next(item for item in list_platforms()["platforms"]
                        if item["id"] == "visium")
    assert "caller_mutation" not in fresh_visium["qualified_profiles"][0]["input_layers"]


def test_dataset_catalog_exposes_audited_bruker_cosmx_fov():
    catalog = list_datasets()
    dataset = next(item for item in catalog["datasets"]
                   if item["id"] == "cosmx_bruker_halfbrain_fov001_raw_calls")
    assert dataset["availability"] == "existing_gs150"
    assert dataset["inputs"]["imported"].endswith("cosmx_bruker_halfbrain_fov001_import_v3/spatial.h5ad")
    assert "53 cells and 950 endogenous targets" in dataset["limitations"]
    assert "FOV-local pixels without global calibration" in dataset["limitations"]


def test_platform_catalog_exposes_gsm8636485_native_merscope_cell_table():
    platform = next(item for item in list_platforms()["platforms"]
                    if item["id"] == "merfish_merscope")
    profile = next(item for item in platform["qualified_profiles"]
                   if item["profile_id"] == "gsm8636485_spatialdata_io_native_cell_table")
    assert profile["export_version"] == "GSE282124 GSM8636485; software release not reported"
    assert profile["evidence"] == "exact_gene_and_blank_counts_ordered_cell_axis_metadata_and_centroid_source_comparison"
    assert "no persisted Zarr" in profile["scope"]


def test_dataset_catalog_exposes_bounded_spatch_bin2cell_workflow():
    catalog = list_datasets()
    dataset = next(item for item in catalog["datasets"] if item["id"] == "spatch_visium_hd_coad_tile1")
    assert "tile_bin2cell_reconstruction" in dataset["use"]
    assert dataset["inputs"]["bin2cell_reconstruction"].endswith(
        "spatch_visium_hd_coad_tile1_bin2cell_v1/spatial.h5ad")
    assert "895 nuclear regions from 8,320 assigned bins and retained 54,219 unassigned bins" in dataset["limitations"]
    assert "no whole-slide calibration" in dataset["limitations"]
