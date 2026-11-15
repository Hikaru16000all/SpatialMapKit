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
