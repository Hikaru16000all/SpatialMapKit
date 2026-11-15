import json
import pytest
from spatialmapkit.errors import ContractError
from spatialmapkit.modality_comparison import compare_modality_reports
from spatialmapkit.mcp_server import MappingTools


def test_common_domain_excludes_undefined_and_rejects_misaligned_truth(tmp_path):
    base = {"metric": "modality_feature_recovery", "observed": "truth.h5ad", "evidence": "heldout_features",
            "scored_spatial_ids": ["a", "b"], "feature_ids": ["x", "y", "z"],
            "scored_spatial_units": 2, "coverage_of_predicted_units": 1.0, "mse": 1.0,
            "pearson": [0.2, None, 0.8], "auroc": [0.5, 0.8, None], "average_precision": [.1, .2, None]}
    other = dict(base, pearson=[0.4, 0.9, None])
    one, two = tmp_path / "one.json", tmp_path / "two.json"
    one.write_text(json.dumps(base))
    two.write_text(json.dumps(other))
    result = compare_modality_reports({"a": one, "b": two}, tmp_path / "comparison.json")
    assert result["metrics"]["pearson"]["common_defined_features"] == 1
    assert result["metrics"]["pearson"]["common_mean_per_method"] == {"a": .2, "b": .4}
    config = {"schema_version": 1, "reports": {"a": "one.json", "b": "two.json"},
              "output": "bounded", "budget": {"memory_gib": 1}}
    (tmp_path / "config.json").write_text(json.dumps(config))
    assert MappingTools(tmp_path).call("inspect_operation", {"config_path": "config.json", "operation": "modality_comparison"})["operation"] == "modality_comparison"
    other["feature_ids"] = ["y", "x", "z"]
    two.write_text(json.dumps(other))
    with pytest.raises(ContractError, match="same observed truth"):
        compare_modality_reports({"a": one, "b": two}, tmp_path / "bad.json")
