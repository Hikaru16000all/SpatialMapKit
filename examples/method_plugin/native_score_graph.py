"""Small external producers for the native score-graph interchange.

Run the fixed toy axes:
    python examples/method_plugin/native_score_graph.py OUTPUT_DIRECTORY

Run against the bundled demo H5ADs:
    python examples/method_plugin/native_score_graph.py --h5ad SPATIAL_H5AD REFERENCE_H5AD OUTPUT_DIRECTORY

This deliberately tiny embedding example documents the interchange only; it is
not a biological method recommendation or a production-scale implementation.
The H5AD route refuses over 100,000 edges or a conservative 512 MiB working set.
"""
import sys
import platform

import numpy as np
from importlib.metadata import version
from scipy import sparse

from spatialmapkit.data import matrix_storage, read_matrix
from spatialmapkit.score_io import write_score_graph


def main(output_directory):
    # Replace these toy embeddings and IDs with method-owned, truth-free outputs.
    spatial_ids = ["query-1", "query-2"]
    reference_ids = ["reference-1", "reference-2", "reference-3"]
    spatial_embedding = np.asarray([[0.0, 0.0], [1.0, 0.0]])
    reference_embedding = np.asarray([[0.1, 0.0], [1.1, 0.0], [3.0, 2.0]])

    # Native score semantics: negative squared Euclidean distance. All pairs
    # are supported; this example performs no top-k or truth-based pruning.
    delta = spatial_embedding[:, None, :] - reference_embedding[None, :, :]
    scores = -(delta * delta).sum(axis=2)
    rows, columns = np.indices(scores.shape)
    write_score_graph(output_directory, row_indices=rows.ravel(), column_indices=columns.ravel(),
        scores=scores.ravel(), spatial_ids=spatial_ids, reference_ids=reference_ids,
        method_id="developer_embedding_demo", source_version="example-1.0.0",
        score_semantics="negative_distance", adaptation="toy negative squared Euclidean distance",
        environment={"python": platform.python_version(), "packages": {
            "numpy": np.__version__, "spatialmapkit": version("spatialmapkit")}},
        method_parameters={"embedding_dimensions": 2, "distance": "squared_euclidean"},
        model_assets={})


def main_h5ad(spatial_path, reference_path, output_directory):
    """Write a complete cosine graph for small H5ADs using their exact IDs."""
    spatial_size = matrix_storage(spatial_path)
    reference_size = matrix_storage(reference_path)
    n_spatial, n_features = spatial_size["shape"]
    n_reference, reference_features = reference_size["shape"]
    edge_count = n_spatial * n_reference
    memory_mib = 512
    estimated_bytes = (spatial_size["working_bytes"] + reference_size["working_bytes"]
                       + edge_count * 32 + (n_features + reference_features) * 64)
    if edge_count > 100_000:
        raise SystemExit("toy H5AD producer refuses more than 100,000 complete-graph edges")
    if estimated_bytes > memory_mib * 1024**2:
        raise SystemExit(f"toy H5AD producer estimate exceeds its {memory_mib} MiB memory bound")

    spatial = read_matrix(spatial_path)
    reference = read_matrix(reference_path)
    try:
        shared = [name for name in spatial.var_names if name in reference.var_names]
        if len(shared) < 2:
            raise SystemExit("at least two exactly shared feature IDs are required")
        left = sparse.csr_matrix(spatial[:, shared].X, dtype=np.float64)
        right = sparse.csr_matrix(reference[:, shared].X, dtype=np.float64)
        left_norm = np.sqrt(np.asarray(left.multiply(left).sum(axis=1)).ravel())
        right_norm = np.sqrt(np.asarray(right.multiply(right).sum(axis=1)).ravel())
        if (left_norm == 0).any() or (right_norm == 0).any():
            raise SystemExit("zero-support rows cannot receive invented cosine candidate edges")
        left = sparse.diags(1 / left_norm) @ left
        right = sparse.diags(1 / right_norm) @ right
        scores = (left @ right.T).toarray()
        rows = np.repeat(np.arange(n_spatial, dtype=np.int32), n_reference)
        columns = np.tile(np.arange(n_reference, dtype=np.int32), n_spatial)
        write_score_graph(output_directory, row_indices=rows, column_indices=columns,
            scores=scores.ravel(), spatial_ids=spatial.obs_names.tolist(),
            reference_ids=reference.obs_names.tolist(), method_id="developer_h5ad_cosine_demo",
            source_version="example-1.1.0", score_semantics="similarity",
            adaptation="complete-support cosine over exact shared H5AD var_names",
            environment={"python": platform.python_version(), "packages": {
                "anndata": version("anndata"), "numpy": np.__version__,
                "scipy": version("scipy"), "spatialmapkit": version("spatialmapkit")}},
            method_parameters={"metric": "cosine", "shared_feature_count": len(shared),
                "feature_link_policy": "exact var_names intersection", "support": "all pairs"},
            model_assets={})
    finally:
        spatial.file.close()
        reference.file.close()


if __name__ == "__main__":
    if len(sys.argv) == 2:
        main(sys.argv[1])
    elif len(sys.argv) == 5 and sys.argv[1] == "--h5ad":
        main_h5ad(sys.argv[2], sys.argv[3], sys.argv[4])
    else:
        raise SystemExit("usage: python native_score_graph.py NEW_OUTPUT_DIRECTORY | --h5ad SPATIAL_H5AD REFERENCE_H5AD NEW_OUTPUT_DIRECTORY")
