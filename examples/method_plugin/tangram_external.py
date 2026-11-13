"""Run pinned native Tangram externally and export its complete positive score graph.

Example: python tangram_external.py SPATIAL.h5ad REFERENCE.h5ad NEW_SCORE_GRAPH
This deliberately small CPU example is interface evidence, not a recommendation.
"""
from importlib.metadata import version
import platform
import sys

import anndata as ad
import numpy as np
import pandas as pd
import tangram as tg
import torch

from spatialmapkit.data import matrix_storage, read_matrix
from spatialmapkit.score_io import write_score_graph


def main(spatial_path, reference_path, output):
    if version("tangram-sc") != "1.0.4":
        raise SystemExit("this example requires tangram-sc==1.0.4 in its pinned environment")
    spatial_shape = matrix_storage(spatial_path)
    reference_shape = matrix_storage(reference_path)
    if spatial_shape["shape"][0] * reference_shape["shape"][0] > 100_000:
        raise SystemExit("example refuses more than 100,000 native pair scores")
    if spatial_shape["working_bytes"] + reference_shape["working_bytes"] > 512 * 1024**2:
        raise SystemExit("example input estimate exceeds 512 MiB; use a separately budgeted producer")
    spatial, reference = read_matrix(spatial_path), read_matrix(reference_path)
    reference_genes = set(reference.var_names)
    genes = [name for name in spatial.var_names if name in reference_genes]
    if len(genes) < 2:
        raise SystemExit("at least two exact shared feature IDs are required")
    # Keep only expression and ID axes: no annotations or evaluator truth.
    ref = ad.AnnData(reference[:, genes].X.copy(), obs=pd.DataFrame(index=reference.obs_names.copy()),
                     var=pd.DataFrame(index=genes))
    query = ad.AnnData(spatial[:, genes].X.copy(), obs=pd.DataFrame(index=spatial.obs_names.copy()),
                       var=pd.DataFrame(index=genes))
    tg.pp_adatas(ref, query, genes=genes, gene_to_lowercase=False)
    for key in ("training_genes", "overlap_genes"):
        eligible = set(ref.uns[key])
        ref.uns[key] = query.uns[key] = [gene for gene in genes if gene in eligible]
    if len(ref.uns["training_genes"]) < 2:
        raise SystemExit("Tangram retained fewer than two nonzero training genes")
    np.random.seed(17)
    torch.manual_seed(17)
    native = tg.map_cells_to_space(ref, query, mode="cells", device="cpu", num_epochs=20,
                                   random_state=17, learning_rate=0.1,
                                   density_prior="rna_count_based", verbose=False)
    if native.obs_names.tolist() != reference.obs_names.tolist() or native.var_names.tolist() != spatial.obs_names.tolist():
        raise SystemExit("native Tangram axes differ from the complete frozen inputs")
    scores = np.asarray(native.X).T
    if not np.isfinite(scores).all() or (scores < 0).any():
        raise SystemExit("native Tangram returned invalid probabilities")
    rows, columns = np.nonzero(scores > 0)
    write_score_graph(output, row_indices=rows, column_indices=columns, scores=scores[rows, columns],
        spatial_ids=spatial.obs_names.tolist(), reference_ids=reference.obs_names.tolist(),
        method_id="external_tangram", source_version="tangram-sc==1.0.4",
        score_semantics="probability",
        adaptation="native reference-by-spatial probabilities transposed; every positive edge retained; unique decoding is separate",
        environment={"python": platform.python_version(), "packages": {"tangram-sc": version("tangram-sc"),
            "torch": str(torch.__version__), "anndata": version("anndata"), "spatialmapkit": version("spatialmapkit")}},
        method_parameters={"num_epochs": 20, "seed": 17, "learning_rate": 0.1,
            "density_prior": "rna_count_based", "training_features": list(ref.uns["training_genes"]),
            "feature_order": "frozen spatial axis after native zero-gene filtering"}, model_assets={})


if __name__ == "__main__":
    if len(sys.argv) != 4:
        raise SystemExit("usage: tangram_external.py SPATIAL.h5ad REFERENCE.h5ad NEW_SCORE_GRAPH")
    main(*sys.argv[1:])
