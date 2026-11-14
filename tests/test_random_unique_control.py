import json

import anndata as ad
import numpy as np
import pandas as pd
from scipy import sparse

from spatialmapkit.operations import operation_api
from spatialmapkit.random_unique_control import (
    inspect_random_control,
    load_random_control_config,
    prepare_random_control,
)


def test_seeded_random_control_is_one_to_one_and_transfers_original_rows(tmp_path):
    manifest = tmp_path / "query.json"
    manifest.write_text(json.dumps({"schema_version": 1,
        "status": "frozen_coordinate_only_split", "task": "cell_unique",
        "query_sample_size": 3, "query_ids": ["q1", "q2", "q3"]}))
    reference_path = tmp_path / "protein.h5ad"
    reference = ad.AnnData(X=sparse.csr_matrix([[1, 0], [0, 2], [3, 0], [0, 4]]),
        obs=pd.DataFrame(index=["r1", "r2", "r3", "r4"]),
        var=pd.DataFrame(index=["p1", "p2"]))
    reference.write_h5ad(reference_path)
    config_path = tmp_path / "control.json"
    output = tmp_path / "control"
    config_path.write_text(json.dumps({"schema_version": 1,
        "query_manifest": str(manifest), "reference_protein": str(reference_path),
        "seed": 23, "output": str(output),
        "budget": {"memory_gib": 2, "disk_gib": 0.1, "threads": 1,
                   "timeout_seconds": 60, "max_output_gib": 0.1}}))
    config = load_random_control_config(config_path)
    loader, inspector, worker = operation_api("random_unique_control")
    assert loader(config_path)["seed"] == 23
    assert worker == "spatialmapkit.random_unique_control_worker"
    assert inspector(config)["uniform_injection_feasible"]
    assert inspect_random_control(config)["truth_read"] is False
    result = prepare_random_control(config)
    assert result["unique_references"] == 3
    assignments = pd.read_csv(output / "assignments.tsv", sep="\t")
    assert assignments.spatial_id.tolist() == ["q1", "q2", "q3"]
    assert assignments.reference_id.nunique() == 3
    predicted = ad.read_h5ad(result["prediction"])
    lookup = {name: i for i, name in enumerate(reference.obs_names)}
    expected = reference.X[[lookup[value] for value in assignments.reference_id]]
    np.testing.assert_array_equal(predicted.X.toarray(), expected.toarray())
    assert predicted.uns["spatialmapkit_transfer"]["value_semantics"] == "selected_original_measurements"


def test_random_control_rejects_reference_shortage(tmp_path):
    manifest = tmp_path / "query.json"
    manifest.write_text(json.dumps({"schema_version": 1,
        "status": "frozen_coordinate_only_split", "task": "cell_unique",
        "query_sample_size": 2, "query_ids": ["q1", "q2"]}))
    reference_path = tmp_path / "protein.h5ad"
    ad.AnnData(X=sparse.csr_matrix([[1]]), obs=pd.DataFrame(index=["r1"]),
        var=pd.DataFrame(index=["p1"])).write_h5ad(reference_path)
    config = {"query_manifest": str(manifest), "reference_protein": str(reference_path),
        "seed": 1, "output": str(tmp_path / "control"),
        "budget": {"memory_gib": 2, "disk_gib": 0.1, "threads": 1,
                   "timeout_seconds": 60, "max_output_gib": 0.1}}
    try:
        inspect_random_control(config)
    except Exception as exc:
        assert "smaller than the frozen query" in str(exc)
    else:
        raise AssertionError("reference shortage should fail preflight")
