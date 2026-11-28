import itertools

import anndata as ad
import numpy as np
import pandas as pd
import pytest
from scipy import sparse
from scipy.stats import pearsonr, spearmanr

from spatialmapkit.data import read_matrix, transfer_paired
from spatialmapkit.errors import ContractError, InfeasibleMapping
from spatialmapkit.evaluation import feature_metrics, identity_metrics
from spatialmapkit.matching import assign_cells, assign_spots
from spatialmapkit.methods import correlation_candidate_scores, correlation_scores


def test_candidate_correlations_are_exact_on_retained_edges_for_all_storage_pairs():
    rng = np.random.default_rng(20261128)
    left = rng.normal(size=(7, 13))
    right = rng.normal(size=(19, 13))
    for metric in ("pearson", "cosine"):
        exact, _ = correlation_scores(left, right, metric=metric)
        for query, reference in ((left, right),
                                 (sparse.csr_matrix(left), sparse.csr_matrix(right)),
                                 (sparse.csr_matrix(left), right),
                                 (left, sparse.csr_matrix(right))):
            rows, columns, values, provenance = correlation_candidate_scores(
                query, reference, metric=metric, candidate_k=4, block_rows=3)
            np.testing.assert_allclose(values, exact[rows[:, None], columns], rtol=1e-12, atol=1e-12)
            assert provenance["candidate_policy"] == "exact_top_k_per_query"
            assert provenance["candidate_global_optimum_guaranteed"] is False


def test_candidate_top_k_ties_follow_reference_order():
    query = np.asarray([[1.0, 2.0, 3.0]])
    reference = np.asarray([[3.0, 2.0, 1.0], [3.0, 2.0, 1.0],
                            [3.0, 2.0, 1.0], [3.0, 2.0, 1.0]])
    first = correlation_candidate_scores(query, reference, metric="pearson", candidate_k=2)
    second = correlation_candidate_scores(query, reference, metric="pearson", candidate_k=2)
    assert first[1].tolist() == [[0, 1]]
    assert np.array_equal(first[1], second[1])
    assert np.array_equal(first[2], second[2])


def test_read_matrix_accepts_signed_finite_scoring_layers(tmp_path):
    matrix = ad.AnnData(sparse.csr_matrix([[-1.0, 0.0, 1.0], [2.0, -3.0, 1.0]]),
        obs=pd.DataFrame(index=["q1", "q2"]), var=pd.DataFrame(index=["g1", "g2", "g3"]))
    path = tmp_path / "signed.h5ad"
    matrix.write_h5ad(path)
    loaded = read_matrix(path)
    np.testing.assert_array_equal(loaded.X.toarray(), matrix.X.toarray())


def test_exact_assignment_matches_exhaustive_search():
    rng = np.random.default_rng(12)
    for n in range(1, 5):
        for _ in range(10):
            scores = rng.normal(size=(n, n + 1))
            support = rng.random(scores.shape) > 0.3
            possible = [p for p in itertools.permutations(range(n + 1), n)
                        if all(support[i, j] for i, j in enumerate(p))]
            args = (scores, support, [f"s{i}" for i in range(n)], [f"r{i}" for i in range(n + 1)])
            if not possible:
                with pytest.raises(InfeasibleMapping):
                    assign_cells(*args)
            else:
                result = assign_cells(*args)
                assert sum(result.scores) == pytest.approx(max(sum(scores[i, j] for i, j in enumerate(p)) for p in possible))
                assert len(set(result.reference_ids)) == n


def test_complete_support_assignment_reuses_scores_without_mutating_input():
    scores = np.array([[8.0, 7.0, 1.0, 0.0], [0.0, 2.0, 8.0, 7.0]])
    original = scores.copy()
    result = assign_cells(scores, np.ones(scores.shape, dtype=bool),
                          ["s1", "s2"], ["r1", "r2", "r3", "r4"])

    assert result.reference_ids == ("r1", "r3")
    assert sum(result.scores) == pytest.approx(16.0)
    np.testing.assert_array_equal(scores, original)


def test_complete_dense_positive_ties_decode_to_exact_unique_assignment():
    scores = np.ones((3, 5), dtype=float)
    original = scores.copy()
    spatial_ids = ["s1", "s2", "s3"]
    reference_ids = ["r1", "r2", "r3", "r4", "r5"]

    result = assign_cells(scores, np.ones(scores.shape, dtype=bool), spatial_ids, reference_ids)

    assert set(result.spatial_ids) == set(spatial_ids)
    assert len(result.reference_ids) == len(spatial_ids)
    assert len(set(result.reference_ids)) == len(spatial_ids)
    assert set(result.reference_ids) <= set(reference_ids)
    assert sum(result.scores) == pytest.approx(3.0)
    np.testing.assert_array_equal(scores, original)


def test_hall_deficiency_is_not_repaired():
    with pytest.raises(InfeasibleMapping):
        assign_cells([[1, 9], [2, 8]], np.array([[True, False], [True, False]]), ["a", "b"], ["x", "y"])


def test_forbidden_and_signed_edges_preserved():
    result = assign_cells([[-3, 100], [-2, -7]], np.array([[True, False], [True, True]]), ["a", "b"], ["x", "y"])
    assert result.reference_ids == ("x", "y")
    assert result.scores == (-3, -7)


def test_explicit_support_and_unique_ids_required():
    with pytest.raises(ContractError):
        assign_cells([[1]], [[1]], ["a"], ["x"])
    with pytest.raises(ContractError):
        assign_cells([[1, 2]], [[True, True]], ["a"], ["x", "x"])


def test_capacity_slots_use_references_once():
    result = assign_spots([[8, 7, 1, 0], [0, 2, 8, 7]], np.ones((2, 4), dtype=bool),
                          ["s1", "s2"], ["r1", "r2", "r3", "r4"], [2, 1], capacity_source="image_estimate")
    assert result.spatial_ids == ("s1", "s1", "s2")
    assert len(set(result.reference_ids)) == 3
    assert result.provenance["capacity_source"] == "image_estimate"


def test_same_section_registered_mxif_capacity_provenance_is_accepted():
    result = assign_spots([[3, 2]], np.ones((1, 2), dtype=bool),
                          ["s"], ["r1", "r2"], [1],
                          capacity_source="same_section_registered_mxif_cell_count")
    assert result.provenance["capacity_source"] == "same_section_registered_mxif_cell_count"


@pytest.mark.parametrize("capacities", [[-1], [1.2], [True]])
def test_invalid_capacities_fail(capacities):
    with pytest.raises(ContractError):
        assign_spots([[1]], [[True]], ["s"], ["r"], capacities, capacity_source="user")


def test_paired_transfer_uses_identity_not_row_order():
    result = assign_cells([[3, 0], [0, 3]], np.ones((2, 2), dtype=bool), ["s1", "s2"], ["r1", "r2"])
    source = ad.AnnData(sparse.csr_matrix([[9, 8], [1, 2]]),
                        obs=pd.DataFrame(index=["r2", "r1"]), var=pd.DataFrame(index=["p1", "p2"]))
    selected = transfer_paired(result, source, modality_name="protein")
    np.testing.assert_array_equal(selected.X.toarray(), [[1, 2], [9, 8]])
    np.testing.assert_array_equal(source.X.toarray(), [[9, 8], [1, 2]])
    with pytest.raises(ContractError, match="lacks"):
        transfer_paired(result, source[:1], modality_name="protein")


def test_constant_pearson_rows_have_no_invented_candidates():
    scores, support = correlation_scores([[1, 1, 1], [1, 2, 3]], [[1, 2, 3], [3, 2, 1]])
    assert not support[0].any()
    np.testing.assert_allclose(scores[1], [1, -1])


def test_sparse_cosine_matches_dense_without_densifying_expression(monkeypatch):
    left = np.array([[1., 0., 4., 0.], [0., 0., 0., 0.], [-2., 1., 0., 3.]])
    right = np.array([[0., 2., 1., 0.], [1., 0., 4., 0.], [0., 0., 0., 0.], [3., -1., 0., 2.], [0., 0., -1., 1.]])
    expected, expected_support = correlation_scores(left, right, metric="cosine")
    original = sparse.csr_matrix.toarray
    conversions = []
    def toarray(matrix, *args, **kwargs):
        conversions.append(matrix.shape)
        return original(matrix, *args, **kwargs)
    monkeypatch.setattr(sparse.csr_matrix, "toarray", toarray)
    actual, support = correlation_scores(sparse.csr_matrix(left), sparse.csr_matrix(right), metric="cosine")
    np.testing.assert_allclose(actual, expected, rtol=1e-14, atol=1e-15)
    np.testing.assert_array_equal(support, expected_support)
    assert conversions == [(3, 5)]
    assert not support[1].any() and not support[:, 2].any()


def test_evaluation_keeps_undefined_and_partial_truth():
    metrics = feature_metrics([[1, 1], [2, 1], [3, 1]], [[1, 1], [2, 1], [3, 1]])
    assert metrics["pearson"][0] == pytest.approx(1)
    assert metrics["pearson"][1] is None
    assert metrics["valid"] == 1
    result = assign_cells([[1, 0], [0, 1]], np.ones((2, 2), dtype=bool), ["s1", "s2"], ["r1", "r2"])
    report = identity_metrics(result, {"s1": "r1"})
    assert report["valid"] == 1 and report["total"] == 2 and report["value"] == 1


def test_vectorized_feature_metrics_match_scipy_with_ties_and_constants():
    rng = np.random.default_rng(20261112)
    predicted = rng.integers(0, 5, size=(41, 37)).astype(float)
    observed = rng.integers(0, 5, size=(41, 37)).astype(float)
    predicted[:, -1] = 3
    observed[:, -1] = np.arange(41)

    actual = feature_metrics(predicted, observed)
    for column in range(predicted.shape[1] - 1):
        assert actual["pearson"][column] == pytest.approx(
            pearsonr(predicted[:, column], observed[:, column]).statistic)
        assert actual["spearman"][column] == pytest.approx(
            spearmanr(predicted[:, column], observed[:, column]).statistic)
    assert actual["pearson"][-1] is None
    assert actual["spearman"][-1] is None
    assert actual["valid"] == predicted.shape[1] - 1
