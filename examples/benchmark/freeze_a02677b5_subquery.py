"""Freeze the coordinate-only A02677B5 protein-evaluation query split."""

from __future__ import annotations

import argparse
import json
from pathlib import Path

import anndata as ad
import numpy as np


def freeze(rna_path: Path, protein_path: Path, output: Path, *, sample_size: int,
           seed: int, code_version: str) -> dict:
    project_root = Path(__file__).resolve().parents[2]
    rna_path, protein_path, output = map(
        lambda item: item.resolve(), (rna_path, protein_path, output)
    )
    if not rna_path.is_file() or not protein_path.is_file():
        raise ValueError("both source H5ADs must exist")
    if output.exists() or not output.is_relative_to(project_root):
        raise ValueError("manifest output must be a new file inside the project root")
    if sample_size <= 0 or seed < 0:
        raise ValueError("sample size must be positive and seed nonnegative")

    rna = ad.read_h5ad(rna_path, backed="r")
    protein = ad.read_h5ad(protein_path, backed="r")
    try:
        rna_ids = np.asarray(rna.obs_names.astype(str))
        protein_ids = np.asarray(protein.obs_names.astype(str))
        if (len(np.unique(rna_ids)) != len(rna_ids)
                or len(np.unique(protein_ids)) != len(protein_ids)):
            raise ValueError("source observation IDs must be unique before intersection")
        eligible_ids, rna_rows, protein_rows = np.intersect1d(
            rna_ids, protein_ids, assume_unique=True, return_indices=True
        )
        if len(eligible_ids) < sample_size:
            raise ValueError("coordinate-paired spatial axis is smaller than the frozen sample")

        rna_coords = np.asarray(rna.obsm["spatial"])[rna_rows]
        protein_coords = np.asarray(protein.obsm["spatial"])[protein_rows]
        if (rna_coords.shape != (len(eligible_ids), 2)
                or not np.isfinite(rna_coords).all()
                or not np.array_equal(rna_coords, protein_coords)):
            raise ValueError("paired source IDs must have identical finite 2D coordinates")

        rng = np.random.Generator(np.random.PCG64(seed))
        chosen_rows = rng.choice(len(eligible_ids), size=sample_size, replace=False)
        chosen_ids = np.sort(eligible_ids[chosen_rows])
        chosen_index = np.searchsorted(eligible_ids, chosen_ids)
        chosen_coords = rna_coords[chosen_index]

        x_edges = np.quantile(rna_coords[:, 0], np.linspace(0, 1, 11))
        y_edges = np.quantile(rna_coords[:, 1], np.linspace(0, 1, 11))
        x_bin = np.clip(np.searchsorted(x_edges, chosen_coords[:, 0], side="right") - 1, 0, 9)
        y_bin = np.clip(np.searchsorted(y_edges, chosen_coords[:, 1], side="right") - 1, 0, 9)
        bin_counts = np.bincount(x_bin * 10 + y_bin, minlength=100).reshape(10, 10)
        supported_bins = int(np.count_nonzero(bin_counts >= 20))
        if supported_bins != 82:
            raise ValueError(
                f"coordinate preflight changed: expected 82 supported bins, observed {supported_bins}"
            )

        result = {
            "schema_version": 1,
            "code_version": code_version,
            "status": "frozen_coordinate_only_split",
            "task": "cell_unique",
            "query_sample_size": int(sample_size),
            "eligible_paired_query_count": int(len(eligible_ids)),
            "query_coverage_fraction": float(sample_size / len(eligible_ids)),
            "selection": {
                "algorithm": "NumPy Generator with PCG64; uniform sampling without replacement",
                "seed": int(seed),
                "eligible_id_order": "lexicographically sorted coordinate-derived obs IDs",
                "selected_id_order": "lexicographically sorted",
                "features_or_measurement_values_read": False,
                "mapping_outputs_read": False,
            },
            "spatial_coverage": {
                "grid": "10x10 bins defined by decile edges from the full coordinate-paired universe",
                "minimum_selected_cells_per_evaluable_bin": 20,
                "supported_bins": supported_bins,
                "total_bins": 100,
                "x_edges": [float(value) for value in x_edges],
                "y_edges": [float(value) for value in y_edges],
                "selected_cell_counts_by_bin": bin_counts.tolist(),
            },
            "query_ids": chosen_ids.tolist(),
            "source_axes": {
                "rna_h5ad": rna_path.name,
                "protein_h5ad": protein_path.name,
                "paired_coordinate_ids": int(len(eligible_ids)),
                "coordinate_equality_checked_for_all_paired_ids": True,
            },
            "limitations": [
                "4.80% dispersed spatial-cell subquery; not a whole-chip mapping result",
                "cross-sample assignment IDs do not represent true cell identities",
            ],
        }
    finally:
        rna.file.close()
        protein.file.close()

    output.parent.mkdir(parents=True, exist_ok=True)
    output.write_text(json.dumps(result, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    return result


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("rna", type=Path)
    parser.add_argument("protein", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--sample-size", type=int, default=10_000)
    parser.add_argument("--seed", type=int, default=20261114)
    parser.add_argument("--code-version", required=True)
    args = parser.parse_args()
    result = freeze(args.rna, args.protein, args.output, sample_size=args.sample_size,
                    seed=args.seed, code_version=args.code_version)
    print(json.dumps({
        "status": result["status"],
        "query_sample_size": result["query_sample_size"],
        "eligible_paired_query_count": result["eligible_paired_query_count"],
        "query_coverage_fraction": result["query_coverage_fraction"],
        "supported_bins": result["spatial_coverage"]["supported_bins"],
    }, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
