import anndata as ad
import numpy as np
import pandas as pd
import pytest

from examples.method_plugin.distmap_external import export_native_scores, inspect_inputs
from spatialmapkit.resources import Budget
from spatialmapkit.score_io import read_score_graph


def _budget():
    return Budget(memory_gib=2, disk_gib=1, threads=1, timeout_seconds=60,
                  max_output_gib=1)


def test_distmap_export_keeps_complete_support_and_column_major_orientation(tmp_path):
    score_path = tmp_path / "scores.bin"
    native = np.asarray([[1.0, 2.0, 3.0], [4.0, 5.0, 6.0]], dtype="<f8")
    score_path.write_bytes(native.tobytes(order="F"))
    graph = tmp_path / "score_graph"

    result = export_native_scores(score_path, graph, ["q1", "q2"],
        ["r1", "r2", "r3"], ["g1", "g2", "g3"],
        {"r_version": "4.3.3", "distmap_version": "0.1.1"})

    rows, columns, scores, manifest = read_score_graph(
        graph, ["q1", "q2"], ["r1", "r2", "r3"],
        expected_feature_ids=["g1", "g2", "g3"])
    assert result["native_supported_edges"] == 6
    assert result["native_score_minimum"] == 1.0
    assert result["native_score_maximum"] == 6.0
    assert list(zip(rows.tolist(), columns.tolist(), scores.tolist())) == [
        (0, 0, 1.0), (1, 0, 4.0), (0, 1, 2.0),
        (1, 1, 5.0), (0, 2, 3.0), (1, 2, 6.0)]
    assert manifest["candidate_policy"] == "explicit_native_support"
    assert manifest["method_parameters"]["support"].startswith("all query-reference")


def test_distmap_preflight_requires_exact_mapping_and_paired_id_axes(tmp_path):
    spatial_path = tmp_path / "spatial.h5ad"
    reference_path = tmp_path / "reference.h5ad"
    paired_path = tmp_path / "paired.h5ad"
    output = tmp_path / "producer"
    spatial = ad.AnnData(np.asarray([[1, 0, 2], [0, 1, 2]], dtype=np.float32),
        obs=pd.DataFrame(index=["q1", "q2"]), var=pd.DataFrame(index=["g1", "g2", "g3"]))
    reference = ad.AnnData(np.asarray([[1, 0, 1], [0, 2, 3], [1, 1, 0]], dtype=np.float32),
        obs=pd.DataFrame(index=["r1", "r2", "r3"]), var=spatial.var.copy())
    paired = ad.AnnData(np.ones((3, 4), dtype=np.float32),
        obs=pd.DataFrame(index=reference.obs_names.copy()),
        var=pd.DataFrame(index=["g1", "g2", "g3", "g4"]))
    spatial.write_h5ad(spatial_path)
    reference.write_h5ad(reference_path)
    paired.write_h5ad(paired_path)

    inspected = inspect_inputs(spatial_path, reference_path, paired_path, output, _budget())
    assert inspected["n_spatial"] == 2
    assert inspected["n_reference"] == 3
    assert inspected["features"] == ["g1", "g2", "g3"]
    assert inspected["truth_input_used"] is False

    reordered = ad.AnnData(reference.X[:, ::-1].copy(),
        obs=reference.obs.copy(), var=reference.var.iloc[::-1].copy())
    reordered.write_h5ad(reference_path, compression="gzip")
    with pytest.raises(ValueError, match="feature axes must match exactly"):
        inspect_inputs(spatial_path, reference_path, paired_path, output, _budget())
