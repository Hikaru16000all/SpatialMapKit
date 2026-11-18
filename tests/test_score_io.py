import numpy as np
import pytest

from spatialmapkit.errors import ContractError
from spatialmapkit.score_io import (read_score_graph, score_graph_edge_row_counts,
                                    write_score_graph)


def test_native_graph_roundtrip_preserves_axes_and_support(tmp_path):
    target = tmp_path / "graph"
    write_score_graph(target, row_indices=[0, 1], column_indices=[1, 0], scores=[0.8, 0.7],
        spatial_ids=["a", "b"], reference_ids=["x", "y", "z"], method_id="my_method",
        source_version="v1", score_semantics="probability", adaptation="native output, no preprocessing")
    rows, columns, scores, manifest = read_score_graph(target, ["a", "b"], ["x", "y", "z"])
    np.testing.assert_array_equal(columns, [1, 0])
    assert manifest["method_id"] == "my_method"
    with pytest.raises(ContractError, match="axes"):
        read_score_graph(target, ["b", "a"], ["x", "y", "z"])


def test_zero_transport_is_not_supported_edge(tmp_path):
    target = tmp_path / "graph"
    write_score_graph(target, row_indices=[0], column_indices=[0], scores=[0.0],
        spatial_ids=["a"], reference_ids=["x"], method_id="my_method", source_version="v1",
        score_semantics="transport", adaptation="none")
    with pytest.raises(ContractError, match="zero"):
        read_score_graph(target, ["a"], ["x"])


def test_feature_axis_is_preserved_and_checked_when_declared(tmp_path):
    target = tmp_path / "graph"
    write_score_graph(target, row_indices=[0], column_indices=[0], scores=[0.8],
        spatial_ids=["a"], reference_ids=["x"], feature_ids=["g2", "g1"],
        method_id="my_method", source_version="v1", score_semantics="similarity",
        adaptation="native output, no preprocessing")
    _, _, _, manifest = read_score_graph(target, ["a"], ["x"],
                                         expected_feature_ids=["g2", "g1"])
    assert manifest["feature_ids"] == ["g2", "g1"]
    with pytest.raises(ContractError, match="feature IDs"):
        read_score_graph(target, ["a"], ["x"], expected_feature_ids=["g1", "g2"])


def test_feature_split_accepts_method_subset_but_rejects_out_of_split_features(tmp_path):
    target = tmp_path / "subset_graph"
    write_score_graph(target, row_indices=[0], column_indices=[0], scores=[0.8],
        spatial_ids=["a"], reference_ids=["x"], feature_ids=["g2", "g1"],
        method_id="my_method", source_version="v1", score_semantics="similarity",
        adaptation="native preprocessing dropped all-zero mapping genes")
    _, _, _, manifest = read_score_graph(target, ["a"], ["x"],
        expected_feature_ids=["g1", "g2", "g3"], allow_feature_subset=True)
    assert manifest["feature_ids"] == ["g2", "g1"]
    with pytest.raises(ContractError, match="feature IDs"):
        read_score_graph(target, ["a"], ["x"],
            expected_feature_ids=["g1", "g3"], allow_feature_subset=True)


def test_score_graph_row_counts_stream_from_archive(tmp_path):
    target = tmp_path / "graph"
    write_score_graph(target, row_indices=[2, 0, 2, 1], column_indices=[0, 1, 2, 0],
        scores=[0.4, 0.8, 0.2, 0.9], spatial_ids=["a", "b", "c"],
        reference_ids=["x", "y", "z"], method_id="my_method", source_version="v1",
        score_semantics="similarity", adaptation="native output, no preprocessing")
    np.testing.assert_array_equal(score_graph_edge_row_counts(target, 3), [1, 1, 2])
