import gzip
import json
import os
from pathlib import Path as _Path
import subprocess
import sys
import time

import anndata as ad
import numpy as np
import pytest
from scipy import io, sparse

from spatialmapkit.errors import ContractError
from spatialmapkit.api import inspect_operation
from spatialmapkit.mcp_server import MappingTools
from spatialmapkit.paired_cohort import (audit_paired_cohort, inspect_cohort,
                                         load_cohort_config, prepare_paired_cohort)
from spatialmapkit.paired_cohort_operation import (inspect_cohort_audit,
                                                  load_cohort_audit_config)


def _source(path, barcodes, feature_rows, values):
    path.mkdir()
    with gzip.open(path / "barcodes.tsv.gz", "wt", encoding="utf-8") as stream:
        stream.write("\n".join(barcodes) + "\n")
    with gzip.open(path / "features.tsv.gz", "wt", encoding="utf-8") as stream:
        stream.write("\n".join("\t".join(row) for row in feature_rows) + "\n")
    with gzip.open(path / "matrix.mtx.gz", "wb") as stream:
        io.mmwrite(stream, sparse.coo_matrix(values, dtype=np.int32))


def test_paired_cohort_namespaces_cells_and_roundtrips_selected_counts(tmp_path):
    first, second = tmp_path / "first", tmp_path / "second"
    features = [("g1", "Gene 1", "Gene Expression"),
                ("p1", "Protein 1", "Antibody Capture"),
                ("g2", "Gene 2", "Gene Expression"),
                ("p2", "Protein 2", "Antibody Capture")]
    _source(first, ["shared", "a"], features,
            [[1, 0], [5, 6], [2, 3], [7, 8]])
    second_features = [("g1", "Gene 1", "Gene Expression"),
                       ("pX", "Protein 1", "Antibody Capture"),
                       ("g2", "Gene 2", "Gene Expression"),
                       ("pY", "Protein 2", "Antibody Capture")]
    _source(second, ["shared"], list(reversed(second_features)),
            [[9], [4], [10], [11]])
    config_path = tmp_path / "cohort.json"
    output = tmp_path / "reference"
    config_path.write_text(json.dumps({"schema_version": 1,
        "samples": [{"sample_id": "GSM1", "source": "first"},
                    {"sample_id": "GSM2", "source": "second"}],
        "rna_feature_ids": ["g2", "g1"], "protein_feature_ids": ["p1"],
        "protein_feature_sources": {"GSM1": {"p1": "p1"}, "GSM2": {"p1": "pX"}},
        "output": "reference", "budget": {"memory_gib": 2, "disk_gib": .01,
        "threads": 1, "timeout_seconds": 60, "max_output_gib": 1}}))
    config = load_cohort_config(config_path)
    assert inspect_cohort(config)["cells"] == 3
    result = prepare_paired_cohort(config)
    assert result["namespaced_ids_unique"] and result["complete_axis_and_value_roundtrip"]
    rna = ad.read_h5ad(output / "reference_rna.h5ad")
    protein = ad.read_h5ad(output / "reference_protein.h5ad")
    assert rna.obs_names.tolist() == ["GSM1:shared", "GSM1:a", "GSM2:shared"]
    assert rna.var_names.tolist() == ["g2", "g1"]
    np.testing.assert_array_equal(rna.X.toarray(), [[2, 1], [3, 0], [4, 11]])
    np.testing.assert_array_equal(protein.X.toarray(), [[5], [6], [10]])
    audit_path = tmp_path / "cohort_audit.json"
    audit_path.write_text(json.dumps({"schema_version": 1,
        "samples": [{"sample_id": "GSM1", "source": "first"},
                    {"sample_id": "GSM2", "source": "second"}],
        "rna_feature_ids": ["g2", "g1"], "protein_feature_ids": ["p1"],
        "protein_feature_sources": {"GSM1": {"p1": "p1"}, "GSM2": {"p1": "pX"}},
        "reference": "reference", "output": "audit_output",
        "budget": {"memory_gib": 2, "disk_gib": .01, "threads": 1,
                   "timeout_seconds": 60, "max_output_gib": 1}}))
    audit_config = load_cohort_audit_config(audit_path)
    normalized_audit_path = tmp_path / "normalized_audit.json"
    normalized_audit_path.write_text(json.dumps(audit_config))
    assert load_cohort_audit_config(normalized_audit_path)["reference"] == str(output)
    assert load_cohort_audit_config(normalized_audit_path)["audit_report"].endswith("result.json")
    assert inspect_cohort_audit(audit_config)["cells"] == 3
    audit_config["audit_report"] = str(tmp_path / "audit.json")
    report = audit_paired_cohort(audit_config)
    assert report["source_axes_and_all_selected_values_exact"]
    assert [x["cells"] for x in report["assays"]["rna"]["source_samples"]] == [2, 1]


def test_paired_cohort_rejects_conflicting_shared_feature_names(tmp_path):
    first, second = tmp_path / "first", tmp_path / "second"
    _source(first, ["a"], [("g", "Gene A", "Gene Expression"),
                            ("p", "Protein", "Antibody Capture")], [[1], [2]])
    _source(second, ["b"], [("g", "Gene B", "Gene Expression"),
                             ("p", "Protein", "Antibody Capture")], [[3], [4]])
    config = {"samples": [{"sample_id": "S1", "source": str(first)},
                          {"sample_id": "S2", "source": str(second)}],
              "rna_feature_ids": ["g"], "protein_feature_ids": ["p"],
              "output": str(tmp_path / "reference"),
              "budget": {"memory_gib": 2, "disk_gib": .01, "threads": 1,
                         "timeout_seconds": 60, "max_output_gib": 1}}
    with pytest.raises(ContractError, match="conflicting display names"):
        inspect_cohort(config)


def test_paired_cohort_rejects_conflicting_shared_protein_names(tmp_path):
    first, second = tmp_path / "first", tmp_path / "second"
    _source(first, ["a"], [("g", "Gene", "Gene Expression"),
                            ("p", "Protein A", "Antibody Capture")], [[1], [2]])
    _source(second, ["b"], [("g", "Gene", "Gene Expression"),
                             ("p", "Protein B", "Antibody Capture")], [[3], [4]])
    config = {"samples": [{"sample_id": "S1", "source": str(first)},
                          {"sample_id": "S2", "source": str(second)}],
              "rna_feature_ids": ["g"], "protein_feature_ids": ["p"],
              "output": str(tmp_path / "reference"),
              "budget": {"memory_gib": 2, "disk_gib": .01, "threads": 1,
                         "timeout_seconds": 60, "max_output_gib": 1}}
    with pytest.raises(ContractError, match="shared protein feature IDs"):
        inspect_cohort(config)


def test_paired_cohort_uses_shared_python_mcp_and_cli_operation(tmp_path):
    first, second = tmp_path / "first", tmp_path / "second"
    features = [("g", "Gene", "Gene Expression"), ("p", "Protein", "Antibody Capture")]
    _source(first, ["a", "b"], features, [[1, 2], [3, 4]])
    _source(second, ["c"], features, [[5], [6]])
    config_path = tmp_path / "cohort.json"
    config_path.write_text(json.dumps({
        "schema_version": 1,
        "samples": [{"sample_id": "S1", "source": "first"},
                    {"sample_id": "S2", "source": "second"}],
        "rna_feature_ids": ["g"], "protein_feature_ids": ["p"],
        "output": "api-reference",
        "budget": {"memory_gib": 2, "disk_gib": .01, "threads": 1,
                   "timeout_seconds": 60, "max_output_gib": 1}}))
    python_result = inspect_operation(config_path, operation="paired_cohort_prepare")
    mcp_result = MappingTools(tmp_path).call("inspect_operation", {
        "operation": "paired_cohort_prepare", "config_path": "cohort.json"})
    assert {key: python_result[key] for key in ("operation", "cells", "rna_features", "protein_features")} == {
        key: mcp_result[key] for key in ("operation", "cells", "rna_features", "protein_features")}
    project = _Path(__file__).resolve().parents[1]
    env = dict(os.environ, PYTHONPATH=str(project / "src"), PYTHONDONTWRITEBYTECODE="1")
    completed = subprocess.run([
        sys.executable, "-m", "spatialmapkit", "run-operation", str(config_path),
        "--operation", "paired_cohort_prepare"], env=env, capture_output=True, text=True, timeout=60)
    assert completed.returncode == 0, completed.stderr
    outcome = json.loads(completed.stdout)
    assert outcome["status"] == "completed"
    assert outcome["cells"] == 3 and outcome["complete_axis_and_value_roundtrip"] is True
    config = json.loads(config_path.read_text())
    config["output"] = "mcp-reference"
    config_path.write_text(json.dumps(config))
    mcp = MappingTools(tmp_path)
    submitted = mcp.call("submit_operation", {"operation": "paired_cohort_prepare",
        "config_path": "cohort.json", "job_directory": "mcp-job", "execute": True})
    assert submitted["state"] == "submitted"
    deadline = time.monotonic() + 30
    while time.monotonic() < deadline:
        status = mcp.call("get_job_status", {"job_directory": "mcp-job"})
        if status["state"] != "running":
            break
        time.sleep(0.1)
    assert status["state"] == "completed", status
    assert status["result"]["cells"] == 3
    audit_path = tmp_path / "cohort-audit.json"
    audit_path.write_text(json.dumps({"schema_version": 1,
        "samples": [{"sample_id": "S1", "source": "first"},
                    {"sample_id": "S2", "source": "second"}],
        "rna_feature_ids": ["g"], "protein_feature_ids": ["p"],
        "reference": "mcp-reference", "output": "audit-output",
        "budget": {"memory_gib": 2, "disk_gib": .01, "threads": 1, "timeout_seconds": 60, "max_output_gib": 1}}))
    mcp.call("submit_operation", {"operation": "paired_cohort_audit",
        "config_path": "cohort-audit.json", "job_directory": "audit-job", "execute": True})
    deadline = time.monotonic() + 30
    while time.monotonic() < deadline:
        audit_status = mcp.call("get_job_status", {"job_directory": "audit-job"})
        if audit_status["state"] != "running":
            break
        time.sleep(0.1)
    assert audit_status["state"] == "completed", audit_status
    assert audit_status["result"]["source_axes_and_all_selected_values_exact"] is True
