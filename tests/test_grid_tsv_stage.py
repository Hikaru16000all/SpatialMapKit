import gzip
import json
import anndata as ad
import numpy as np
import pytest
from spatialmapkit.errors import ContractError
from spatialmapkit.grid_tsv_stage import execute_grid_tsv, load_grid_tsv_config
from spatialmapkit.grid_tsv_audit import execute_grid_audit, load_grid_audit_config
from spatialmapkit.mcp_server import MappingTools


def test_grid_counts_coordinates_and_duplicate_spots(tmp_path):
    source = tmp_path / "source.tsv.gz"
    with gzip.open(source, "wt") as f:
        f.write("X\tg1\tg2\n2x3\t0\t5\n4x1\t3\t0\n")
    config = {"schema_version": 1, "source": "source.tsv.gz", "output": "output", "dataset_id": "example",
              "max_spots": 2, "budget": {"memory_gib": 1}}
    (tmp_path / "config.json").write_text(json.dumps(config))
    assert MappingTools(tmp_path).call("inspect_operation", {"config_path": "config.json", "operation": "grid_tsv_stage"})["capacity_provided"] is False
    result = execute_grid_tsv(load_grid_tsv_config(tmp_path / "config.json"))
    data = ad.read_h5ad(tmp_path / "output/spatial.h5ad")
    np.testing.assert_array_equal(data.X.toarray(), [[0, 5], [3, 0]])
    np.testing.assert_array_equal(data.obsm["spatial"], [[2, 3], [4, 1]])
    assert result["capacity_provided"] is False
    audit_config = {"schema_version": 1, "source": "source.tsv.gz", "imported": "output/spatial.h5ad",
                    "output": "audit", "budget": {"memory_gib": 1}}
    (tmp_path / "audit.json").write_text(json.dumps(audit_config))
    assert execute_grid_audit(load_grid_audit_config(tmp_path / "audit.json"))["all_source_values_exact"]
    with gzip.open(source, "wt") as f:
        f.write("X\tg1\tg2\n2x3\t0\t5\n2x3\t3\t0\n")
    audit_config["output"] = "bad_audit"
    (tmp_path / "audit.json").write_text(json.dumps(audit_config))
    with pytest.raises(ContractError):
        execute_grid_audit(load_grid_audit_config(tmp_path / "audit.json"))
    config["output"] = "bad"
    (tmp_path / "config.json").write_text(json.dumps(config))
    with pytest.raises(ContractError, match="unique"):
        execute_grid_tsv(load_grid_tsv_config(tmp_path / "config.json"))
