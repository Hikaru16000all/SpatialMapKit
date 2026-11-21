import anndata as ad
import numpy as np
import pandas as pd
import pytest

from examples.method_plugin.run_swot_score_graph import (
    estimate_peak_working_bytes,
    git_identity,
    read_inputs,
    validate_expected_axes,
)


def _write_inputs(tmp_path, annotation_ids=("cell-b", "cell-a")):
    spatial = ad.AnnData(
        X=np.array([[1, 2], [2, 1]], dtype=np.float32),
        obs=pd.DataFrame(index=["spot-1", "spot-2"]),
        var=pd.DataFrame(index=["gene-1", "gene-2"]),
    )
    spatial.obsm["spatial"] = np.array([[0.0, 0.0], [1.0, 1.0]])
    reference = ad.AnnData(
        X=np.array([[2, 1], [1, 2]], dtype=np.float32),
        obs=pd.DataFrame(index=["cell-a", "cell-b"]),
        var=pd.DataFrame(index=["gene-1", "gene-2"]),
    )
    annotations = ad.AnnData(
        X=np.zeros((len(annotation_ids), 1), dtype=np.float32),
        obs=pd.DataFrame({"CellType": [f"type-{cell[-1]}" for cell in annotation_ids]},
                         index=list(annotation_ids)),
        var=pd.DataFrame(index=["unused"]),
    )
    spatial_path, reference_path, annotation_path = (
        tmp_path / "spatial.h5ad", tmp_path / "reference.h5ad", tmp_path / "annotations.h5ad"
    )
    spatial.write_h5ad(spatial_path)
    reference.write_h5ad(reference_path)
    annotations.write_h5ad(annotation_path)
    return spatial_path, reference_path, annotation_path


def test_swot_annotation_h5ad_is_aligned_by_exact_reference_ids(tmp_path):
    spatial, reference, annotations = _write_inputs(tmp_path)

    _, aligned, _, _, preflight = read_inputs(spatial, reference, annotations)
    try:
        assert aligned.isbacked
        assert aligned.obs["cell_types"].tolist() == ["type-a", "type-b"]
        assert preflight["reference_celltype_count"] == 2
        assert set(preflight["peak_estimate_by_phase_bytes"]) == {
            "cell_distance_build", "cross_distance_build", "spatial_cost_build",
            "structured_transport",
        }
    finally:
        aligned.file.close()


def test_swot_annotation_h5ad_rejects_a_different_reference_axis(tmp_path):
    spatial, reference, annotations = _write_inputs(tmp_path, ("cell-a", "cell-c"))

    with pytest.raises(ValueError, match="exactly match the complete reference axis"):
        _, aligned, _, _, _ = read_inputs(spatial, reference, annotations)
        aligned.file.close()


def test_swot_resource_estimate_scales_with_dense_reference_axis():
    small, _ = estimate_peak_working_bytes(10, 100_000, 1)
    large, _ = estimate_peak_working_bytes(10, 200_000, 1)

    assert large > 3 * small


def test_swot_manifest_accepts_the_commit_of_an_immutable_snapshot():
    commit = "a" * 40

    assert git_identity(commit) == (commit, False)
    with pytest.raises(ValueError, match="full lowercase Git commit ID"):
        git_identity("not-a-commit")


def test_swot_preflight_rejects_changes_to_frozen_axis_sizes():
    preflight = {"spatial_units": 1991, "reference_cells": 73260, "shared_features": 7768}

    validate_expected_axes(preflight, {
        "spatial_units": 1991,
        "reference_cells": 73260,
        "shared_features": 7768,
    })
    with pytest.raises(ValueError, match="frozen input axis sizes changed"):
        validate_expected_axes(preflight, {"shared_features": 9814})
