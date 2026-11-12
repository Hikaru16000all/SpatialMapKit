"""Minimal external method producer for the native score-graph interchange.

Run with the project environment:
    python examples/method_plugin/native_score_graph.py OUTPUT_DIRECTORY

This deliberately tiny embedding example documents the interchange only; it is
not a biological method recommendation or a production-scale implementation.
"""
import sys
import platform

import numpy as np
from importlib.metadata import version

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


if __name__ == "__main__":
    if len(sys.argv) != 2:
        raise SystemExit("usage: python native_score_graph.py NEW_OUTPUT_DIRECTORY")
    main(sys.argv[1])
