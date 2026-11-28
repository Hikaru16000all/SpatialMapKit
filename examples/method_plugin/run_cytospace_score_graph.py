"""Run CytoSPACE 1.1.0's unchunked bulk path and export its native costs.

This optional plugin is intended for a separately licensed CytoSPACE
environment. It does not change CytoSPACE source or install it into the
SpatialMapKit core environment.
"""
import argparse
import gc
from importlib.metadata import distribution, version
import json
import os
import platform
from pathlib import Path
import shutil
import subprocess
import time

import anndata as ad
import h5py
import numpy as np
import pandas as pd
from scipy import sparse


CYTOSPACE_COMMIT = "6dfc9bd37d8c52697d86d4affd144a427619c81a"
_DENSE_TSV_FEATURE_BLOCK_SIZE = 64
CYTOSPACE_VERSION = "1.1.0"
CYTOSPACE_SOURCE_URL = ("https://github.com/digitalcytometry/cytospace/archive/"
                        f"{CYTOSPACE_COMMIT}.zip")
CYTOSPACE_RELEASE_URL = "https://github.com/digitalcytometry/cytospace/archive/refs/tags/v1.1.0.zip"
CAPACITY_SOURCES = {
    "user", "image_estimate", "independent_estimate",
    "cytospace_rna_estimate",
    "cytospace_rna_training_panel_mcn5",
    "same_section_registered_mxif_cell_count",
    "same_section_CODEX_registered_cell_count",
}


def checked_axis(values, label):
    result = [str(value) for value in values]
    if not result or any(not value.strip() for value in result):
        raise ValueError(f"{label} must contain nonempty IDs")
    if len(set(result)) != len(result):
        raise ValueError(f"{label} contains duplicate IDs")
    if any("\t" in value or "\n" in value or "\r" in value for value in result):
        raise ValueError(f"{label} contains an ID that cannot be represented in TSV")
    return result


def verify_cytospace_installation():
    package = distribution("cytospace")
    if package.version != CYTOSPACE_VERSION:
        raise ValueError(f"this plugin requires cytospace=={CYTOSPACE_VERSION}")
    metadata = package.read_text("direct_url.json")
    if not metadata:
        raise ValueError("CytoSPACE must be installed directly from the pinned official source ZIP")
    direct_url = json.loads(metadata).get("url", "")
    accepted_sources = {CYTOSPACE_SOURCE_URL.lower(), CYTOSPACE_RELEASE_URL.lower()}
    if direct_url.rstrip("/").lower() not in accepted_sources:
        raise ValueError("CytoSPACE install URL does not match the pinned commit or its official v1.1.0 release tag")
    return direct_url


def h5ad_matrix_working_bytes(path):
    """Estimate the loaded H5AD matrix envelope without loading its values."""
    with h5py.File(path, "r") as handle:
        matrix = handle["X"]
        encoding = matrix.attrs.get("encoding-type", "array")
        if isinstance(encoding, bytes):
            encoding = encoding.decode("utf-8")
        shape = tuple(int(value) for value in matrix.attrs.get("shape", ()))
        if not shape and isinstance(matrix, h5py.Dataset):
            shape = tuple(int(value) for value in matrix.shape)
        if len(shape) != 2:
            raise ValueError("H5AD X matrix has no supported two-dimensional shape metadata")
        is_sparse = encoding in {"csr_matrix", "csc_matrix"}
        if is_sparse:
            entries = int(matrix["data"].size)
            # Covers loaded values plus conservative sparse conversion copies.
            return entries * 128 + sum(shape) * 128
        # Dense layers can coexist during conversion, transposition and TSV writing.
        return int(shape[0] * shape[1]) * 64 + sum(shape) * 128


def collapse_capacity_rows(cost_by_slot, location_repeat, capacities):
    """Collapse exact copies of upstream capacity-expanded native cost rows."""
    costs = np.asarray(cost_by_slot, dtype=np.float64)
    locations = np.asarray(location_repeat)
    sizes = np.asarray(capacities)
    if sizes.ndim != 1 or sizes.dtype.kind not in "iu" or (sizes < 0).any():
        raise ValueError("capacities must be a one-dimensional nonnegative integer array")
    if costs.ndim != 2 or costs.shape[0] != int(sizes.sum()):
        raise ValueError("native cost rows do not equal the total declared capacity")
    if locations.ndim != 1 or not np.array_equal(
            locations, np.repeat(np.arange(len(sizes)), sizes.astype(np.int64))):
        raise ValueError("upstream capacity row order differs from the declared spot axis")
    if not np.isfinite(costs).all():
        raise ValueError("native CytoSPACE costs contain nonfinite values")

    spatial_rows = []
    reference_columns = []
    similarity_scores = []
    for spot_index, capacity in enumerate(sizes):
        if capacity == 0:
            continue
        selected = costs[locations == spot_index]
        if selected.shape[0] != int(capacity) or not np.array_equal(
                selected, np.broadcast_to(selected[0], selected.shape)):
            raise ValueError("capacity-expanded rows for a spot are not exactly identical")
        spatial_rows.extend([spot_index] * costs.shape[1])
        reference_columns.extend(range(costs.shape[1]))
        # SpatialMapKit maximizes scores; negating the upstream cost preserves
        # CytoSPACE's cost-minimization ordering without rescaling or pruning.
        similarity_scores.extend((-selected[0]).tolist())
    if not spatial_rows:
        raise ValueError("at least one positive-capacity spot is required")
    return (np.asarray(spatial_rows, dtype=np.int64),
            np.asarray(reference_columns, dtype=np.int64),
            np.asarray(similarity_scores, dtype=np.float64))


def read_capacities(path, spatial_ids, *, dataset_id, slice_id, split_id):
    required = {"dataset_id", "slice_id", "split_id", "spot_id", "cell_count",
                "capacity_source", "mean_cell_numbers", "pipeline_version"}
    frame = pd.read_csv(path, dtype=str, keep_default_na=False)
    if not required.issubset(frame.columns):
        raise ValueError(f"capacity CSV requires these columns: {sorted(required)}")
    selected = frame[(frame["dataset_id"] == dataset_id)
                     & (frame["slice_id"] == slice_id)
                     & (frame["split_id"] == split_id)]
    if selected.empty:
        raise ValueError("capacity CSV has no rows for the selected dataset, slice and split")
    ids = checked_axis(selected["spot_id"].tolist(), "capacity spot IDs")
    if set(ids) != set(spatial_ids):
        raise ValueError("capacity IDs must exactly cover the spatial H5AD axis")
    source_values = set(selected["capacity_source"])
    mean_values = set(selected["mean_cell_numbers"])
    pipeline_values = set(selected["pipeline_version"])
    if (len(source_values) != 1 or "" in source_values
            or len(mean_values) != 1 or "" in mean_values
            or len(pipeline_values) != 1 or "" in pipeline_values):
        raise ValueError("capacity source, mean-cell setting and pipeline version must be nonempty and constant")
    capacity_source = next(iter(source_values))
    if capacity_source not in CAPACITY_SOURCES:
        raise ValueError("capacity_source is not an accepted production provenance value")
    raw = selected["cell_count"].to_numpy()
    try:
        numeric = np.asarray(pd.to_numeric(raw, errors="raise"), dtype=np.float64)
    except (TypeError, ValueError) as exc:
        raise ValueError("capacity values must be finite nonnegative integers") from exc
    if (not np.isfinite(numeric).all() or (numeric < 0).any()
            or not np.equal(numeric, np.floor(numeric)).all()):
        raise ValueError("capacity values must be finite nonnegative integers")
    by_id = dict(zip(ids, numeric.astype(np.int64).tolist()))
    capacities = np.asarray([by_id[spot_id] for spot_id in spatial_ids], dtype=np.int64)
    if capacities.sum() == 0:
        raise ValueError("total spot capacity must be positive")
    provenance = {"dataset_id": dataset_id, "slice_id": slice_id, "split_id": split_id,
                  "capacity_source": capacity_source,
                  "mean_cell_numbers": next(iter(mean_values)),
                  "pipeline_version": next(iter(pipeline_values)),
                  "capacity_input": str(Path(path).resolve())}
    return capacities, provenance


def read_type_fractions(path, reference_types):
    """Read CytoSPACE's official two-row Seurat_weights.txt output."""
    frame = pd.read_csv(path, sep="\t", header=None, dtype=str, keep_default_na=False)
    if frame.shape[0] != 2 or frame.shape[1] < 2 or frame.iloc[:, 0].tolist() != [
            "Index", "Fraction"]:
        raise ValueError("cell-type fractions must use the official Index/Fraction TSV format")
    labels = checked_axis(frame.iloc[0, 1:].tolist(), "fraction cell types")
    if set(labels) != set(reference_types):
        raise ValueError("cell-type fractions must cover the reference annotation labels exactly")
    try:
        fractions = pd.to_numeric(frame.iloc[1, 1:], errors="raise").to_numpy(dtype=np.float64)
    except (TypeError, ValueError) as exc:
        raise ValueError("cell-type fractions must be finite nonnegative numbers") from exc
    if (not np.isfinite(fractions).all() or (fractions < 0).any()
            or not np.isclose(fractions.sum(), 1.0, rtol=0, atol=1e-8)):
        raise ValueError("cell-type fractions must be finite, nonnegative and sum to one")
    if not (fractions > 0).any():
        raise ValueError("at least one cell type must have a positive fraction")
    return labels, fractions


def _r_runtime_environment():
    env = os.environ.copy()
    preload = os.environ.get("CYTOSPACE_R_LIBRARY_PRELOAD")
    if preload:
        env["LD_PRELOAD"] = os.pathsep.join(
            value for value in (preload, env.get("LD_PRELOAD", "")) if value)
    return env


def inspect_official_r_runtime(rscript, *, timeout_seconds=30):
    """Check the pinned CytoSPACE R dependencies before writing dense inputs."""
    rscript = str(rscript)
    version = subprocess.run([rscript, "--version"], check=True, timeout=timeout_seconds,
                             capture_output=True, text=True, env=_r_runtime_environment())
    runtime_version = (version.stdout or version.stderr).strip()
    expression = (
        "packages <- c('argparse','data.table','Seurat','dplyr','Matrix'); "
        "for (package in packages) suppressPackageStartupMessages(library(package, character.only=TRUE)); "
        "cat(as.character(packageVersion('Seurat')), '\\n')")
    checked = subprocess.run([rscript, "-e", expression], check=True,
                             timeout=timeout_seconds, capture_output=True, text=True,
                             env=_r_runtime_environment())
    versions = (checked.stdout or "").strip().splitlines()
    seurat_version = versions[-1].strip() if versions else ""
    if seurat_version != "3.2.3":
        raise ValueError(
            "CytoSPACE v1.1.0's official fraction estimator requires Seurat 3.2.3; "
            f"found {seurat_version or 'no version output'}")
    return {"rscript": rscript, "r_version": runtime_version,
            "seurat_version": seurat_version}


def run_official_fraction_estimator(input_dir, *, downsampling, timeout_seconds,
                                    rscript=None, runtime=None):
    """Run the R estimator shipped inside the verified CytoSPACE distribution."""
    estimator = Path(distribution("cytospace").locate_file(
        "cytospace/get_cellfracs_seuratv3.R"))
    if not estimator.is_file():
        raise ValueError("pinned CytoSPACE package lacks its official Seurat v3 estimator")
    rscript = str(rscript or os.environ.get("CYTOSPACE_RSCRIPT") or shutil.which("Rscript") or "")
    if not rscript:
        raise ValueError("Rscript is unavailable in the pinned CytoSPACE environment")
    env = _r_runtime_environment()
    runtime = runtime or inspect_official_r_runtime(rscript, timeout_seconds=30)
    runtime_version = runtime["r_version"]
    output = input_dir / "spatialmapkit_Seurat_weights.txt"
    command = [rscript, str(estimator),
        "--scrna-path", str(input_dir / "reference_expression.tsv"),
        "--ct-path", str(input_dir / "reference_cell_types.tsv"),
        "--st-path", str(input_dir / "spatial_expression.tsv"),
        "--outdir", str(input_dir), "--prefix", "spatialmapkit_"]
    if downsampling == "disabled":
        command.append("--disable-fraction-downsampling")
    subprocess.run(command, check=True, timeout=timeout_seconds, env=env)
    if not output.is_file():
        raise ValueError("official CytoSPACE estimator completed without Seurat_weights.txt")
    return output, runtime_version


def check_unique_duplicate_sampling(total_cells, labels, fractions, available_by_type):
    """Match CytoSPACE duplicate sampling while rejecting entirely absent types."""
    if total_cells < 0 or len(labels) != len(fractions):
        raise ValueError("total cell count and cell-type fractions are inconsistent")
    # Match upstream cytospace.get_cell_type_fraction exactly: truncate each
    # fraction product, then add the remainder to the first fraction row.
    requested = np.asarray(fractions, dtype=np.float64) * int(total_cells)
    requested = requested.astype(np.int64)
    if len(requested):
        requested[0] += int(total_cells) - int(requested.sum())
    if (requested < 0).any() or int(requested.sum()) != int(total_cells):
        raise ValueError("CytoSPACE native cell-type apportionment is invalid")
    allocations = {}
    shortages = {}
    for label, count in zip(labels, requested):
        count = int(count)
        available = int(available_by_type.get(label, 0))
        if count and not available:
            shortages[label] = (count, available)
        else:
            allocations[label] = {
                "requested_instances": count,
                "available_reference_ids": available,
                "replacement_instances": max(0, count - available),
            }
    if shortages:
        detail = ", ".join(
            f"{label}: requests {count}, has {available}"
            for label, (count, available) in shortages.items())
        raise ValueError(f"requested cell types have no reference cells: {detail}")
    return allocations


def write_mapping_config(path, *, spatial_path, reference_path, graph_directory,
                         capacity_file, capacity_provenance, budget):
    config = {
        "schema_version": 1, "task": "spot_capacity", "method": "native_score_graph",
        "spatial": str(Path(spatial_path).resolve()),
        "reference": str(Path(reference_path).resolve()),
        "capacity_file": str(Path(capacity_file).resolve()),
        "capacity_dataset_id": capacity_provenance["dataset_id"],
        "capacity_slice_id": capacity_provenance["slice_id"],
        "capacity_split_id": capacity_provenance["split_id"],
        "score_graph": str(Path(graph_directory).resolve()),
        "output": "spatialmapkit_mapping", "budget": budget,
    }
    path.write_text(json.dumps(config, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")


def write_upstream_inputs(spatial, reference, features, capacities, type_key,
                          fraction_labels, fractions, input_dir, *, downsample_off):
    input_dir.mkdir(parents=True)
    spatial_ids = checked_axis(spatial.obs_names.tolist(), "spatial IDs")
    reference_ids = checked_axis(reference.obs_names.tolist(), "reference IDs")
    cell_types = reference.obs[type_key]
    if cell_types.isna().any():
        raise ValueError(f"reference annotation {type_key!r} contains missing labels")
    cell_types = cell_types.astype(str).tolist()
    if fraction_labels is not None and set(cell_types) != set(fraction_labels):
        raise ValueError("reference labels differ from the cell-type fraction labels")
    st_x = spatial[:, features].X
    sc_x = reference[:, features].X
    _validate_expression_values(st_x, "spatial", require_integer=False)
    _validate_expression_values(sc_x, "reference", require_integer=not downsample_off)
    if (_row_sums(st_x)[capacities > 0] <= 0).any():
        raise ValueError("a positive-capacity spot has no measured shared-feature values")
    if (_row_sums(sc_x) <= 0).any():
        raise ValueError("a reference cell has no measured shared-feature values")

    _write_feature_by_cell_tsv(input_dir / "spatial_expression.tsv", st_x,
                               features, spatial_ids)
    _write_feature_by_cell_tsv(input_dir / "reference_expression.tsv", sc_x,
                               features, reference_ids)
    pd.DataFrame({"cell_type": cell_types}, index=reference_ids).to_csv(
        input_dir / "reference_cell_types.tsv", sep="\t")
    pd.DataFrame({"cell_count": capacities}, index=spatial_ids).to_csv(
        input_dir / "spot_capacities.tsv", sep="\t")
    if fraction_labels is not None and fractions is not None:
        pd.DataFrame([fractions], index=["fraction"], columns=fraction_labels).to_csv(
            input_dir / "cell_type_fractions.tsv", sep="\t")
    coordinates = np.asarray(spatial.obsm["spatial"], dtype=np.float64)
    if coordinates.shape != (spatial.n_obs, 2) or not np.isfinite(coordinates).all():
        raise ValueError("spatial.obsm['spatial'] must contain finite n_obs × 2 coordinates")
    pd.DataFrame(coordinates, index=spatial_ids, columns=["X", "Y"]).to_csv(
        input_dir / "coordinates.tsv", sep="\t")
    return spatial_ids, reference_ids


def _matrix_value_blocks(matrix, *, row_block_size=128):
    if sparse.issparse(matrix):
        yield matrix.data
        return
    for start in range(0, matrix.shape[0], row_block_size):
        yield np.asarray(matrix[start:start + row_block_size, :])


def _validate_expression_values(matrix, name, *, require_integer):
    for values in _matrix_value_blocks(matrix):
        if not np.isfinite(values).all():
            raise ValueError(f"{name} mapping matrix must contain finite observed values")
        if (values < 0).any():
            raise ValueError("CytoSPACE expression matrices must be nonnegative")
        if require_integer and not np.equal(values, np.floor(values)).all():
            raise ValueError("CytoSPACE's default transcript downsampling requires integer reference counts")


def _row_sums(matrix):
    return np.asarray(matrix.sum(axis=1)).reshape(-1)


def _write_feature_by_cell_tsv(path, matrix, feature_ids, cell_ids):
    """Stream CytoSPACE's dense TSV contract without densifying the full matrix."""
    if matrix.shape != (len(cell_ids), len(feature_ids)):
        raise ValueError("expression matrix dimensions do not match cell and feature IDs")
    for start in range(0, len(feature_ids), _DENSE_TSV_FEATURE_BLOCK_SIZE):
        stop = min(start + _DENSE_TSV_FEATURE_BLOCK_SIZE, len(feature_ids))
        block = matrix[:, start:stop]
        if sparse.issparse(block):
            block = block.T.tocsr().toarray()
        else:
            block = np.asarray(block).T
        pd.DataFrame(block, index=feature_ids[start:stop], columns=cell_ids).to_csv(
            path, sep="\t", mode="w" if start == 0 else "a",
            header=start == 0, index=True)


def capture_upstream(module):
    """Wrap only imported functions; delegate all arguments and results unchanged."""
    captured = {"cost_calls": [], "sampled_ids": None}
    original_cost = module.calculate_cost
    original_sampler = module.sample_single_cells

    def cost_wrapper(*args, **kwargs):
        result = original_cost(*args, **kwargs)
        if captured["cost_calls"]:
            raise ValueError("CytoSPACE made more than one cost call; chunked capture is unsupported")
        captured["cost_calls"].append(result)
        return result

    def sampler_wrapper(*args, **kwargs):
        sampled = original_sampler(*args, **kwargs)
        sampled_ids = sampled.columns.tolist()
        if any(not isinstance(value, str) or not value.strip() for value in sampled_ids):
            raise ValueError("sampled reference IDs must be nonempty strings")
        captured["sampled_ids"] = sampled_ids
        return sampled

    module.calculate_cost = cost_wrapper
    module.sample_single_cells = sampler_wrapper
    return captured, original_cost, original_sampler


def write_graph(graph_dir, *, rows, scores, spatial_ids, reference_ids,
                sampled_ids, features, native_costs, location_repeat, capacities,
                capacity_provenance, method_parameters, environment):
    candidate_lookup = {name: index for index, name in enumerate(reference_ids)}
    source_ids = []
    for upstream_id in sampled_ids:
        if not upstream_id.startswith("CELL_"):
            raise ValueError("upstream sampled reference ID lacks the expected CELL_ prefix")
        source_ids.append(upstream_id[5:])
    if any(name not in candidate_lookup for name in source_ids):
        raise ValueError("upstream sampled source IDs are absent from the complete reference axis")
    # Every CytoSPACE draw is a distinct assignment instance. Its source ID may
    # recur when a rare type is sampled with replacement.
    candidate_columns = np.arange(len(source_ids), dtype=np.int64)
    expected_location_repeat = np.repeat(np.arange(len(capacities)), capacities)
    if not np.array_equal(location_repeat, expected_location_repeat):
        raise ValueError("native cost capacity rows differ from the declared spatial axis")
    expected_rows = np.repeat(np.flatnonzero(capacities > 0), len(source_ids))
    expected_scores = np.concatenate([
        -np.asarray(native_costs)[location_repeat == spot_index][0]
        for spot_index in np.flatnonzero(capacities > 0)
    ])
    if (not np.array_equal(rows, expected_rows)
            or not np.array_equal(scores, expected_scores)):
        raise ValueError("score graph edges differ from the exact collapsed native cost matrix")

    # The cost columns follow CytoSPACE's sampled-instance order.
    repeated_columns = np.tile(candidate_columns, len(rows) // len(candidate_columns))
    if len(repeated_columns) != len(rows):
        raise ValueError("score edge count does not align with sampled references")
    graph_dir.mkdir()
    sampled_counts = {}
    sampled_instances = []
    for index, source_id in enumerate(source_ids):
        occurrence = sampled_counts.get(source_id, 0) + 1
        sampled_counts[source_id] = occurrence
        sampled_instances.append({
            "instance_id": f"sampled-{index:08d}",
            "reference_id": source_id,
            "instance_index": index,
            "source_occurrence": occurrence,
        })
    np.savez_compressed(graph_dir / "edges.npz", row_indices=rows,
                        column_indices=repeated_columns, scores=scores)
    np.savez_compressed(graph_dir / "cytospace_native_costs.npz",
                        capacity_slot_spatial_indices=location_repeat.astype(np.int64),
                        sampled_reference_ids=np.asarray(source_ids, dtype=str),
                        native_costs=np.asarray(native_costs, dtype=np.float64))
    manifest = {
        "schema_version": 1, "method_id": "CytoSPACE",
        "source_version": CYTOSPACE_COMMIT, "score_semantics": method_parameters["score_semantics"],
        "orientation": "spatial_by_reference", "spatial_ids": spatial_ids,
        "reference_ids": reference_ids, "feature_ids": features,
        "sampled_reference_instances": sampled_instances,
        "unique_sampled_reference_ids": len(sampled_counts),
        "sampled_reference_replacement_count": len(source_ids) - len(sampled_counts),
        "adaptation": ("Capture the exact unchunked CytoSPACE native capacity-expanded cost matrix; "
            "collapse only exactly identical rows for each spot; negate native costs because "
            "SpatialMapKit maximizes scores, preserving the native cost-minimization ordering; "
            "retain all costs in cytospace_native_costs.npz; apply the project capacity decoder separately."),
        "truth_input_used": False, "candidate_policy": "explicit_native_support",
        "environment": environment, "method_parameters": method_parameters,
        "model_assets": {},
        "native_cost_artifact": "cytospace_native_costs.npz",
        "sampled_reference_ids": source_ids,
        "capacity_slot_count": int(len(location_repeat)),
        "capacity_source": method_parameters["capacity_source"],
        "capacities": {spot_id: int(value) for spot_id, value in zip(spatial_ids, capacities)},
        "capacity_provenance": capacity_provenance,
    }
    (graph_dir / "manifest.json").write_text(
        json.dumps(manifest, indent=2, ensure_ascii=False, allow_nan=False) + "\n",
        encoding="utf-8")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--spatial", required=True, type=Path)
    parser.add_argument("--reference", required=True, type=Path)
    parser.add_argument("--capacities", required=True, type=Path,
                        help="registered capacity CSV with source and split provenance fields")
    parser.add_argument("--capacity-dataset-id", required=True)
    parser.add_argument("--capacity-slice-id", required=True)
    parser.add_argument("--capacity-split-id", required=True)
    parser.add_argument("--cell-type-fractions", type=Path,
                        help="precomputed official Seurat_weights.txt; omit when running the pinned estimator")
    parser.add_argument("--estimate-cell-type-fractions", action="store_true",
                        help="run the R estimator shipped in the verified CytoSPACE package")
    parser.add_argument("--fraction-estimator-downsampling",
                        choices=("balanced_10000", "disabled"),
                        help="precomputed estimator setting; the embedded estimator defaults to balanced_10000")
    parser.add_argument("--fraction-estimator-timeout-seconds", type=int, default=14400)
    parser.add_argument("--rscript", type=Path,
                        help="Rscript from the official CytoSPACE Seurat 3.2.3 runtime")
    parser.add_argument("--reference-cell-type", default="cell_types")
    parser.add_argument("--output-root", required=True, type=Path)
    parser.add_argument("--memory-gib", type=float, default=32)
    parser.add_argument("--disk-gib", type=float, default=64)
    parser.add_argument("--mapping-timeout-seconds", type=int, default=7200)
    parser.add_argument("--seed", type=int, default=1)
    parser.add_argument("--distance-metric", choices=("Pearson_correlation",
                        "Spearman_correlation", "Euclidean"), default="Pearson_correlation")
    parser.add_argument("--downsample-off", action="store_true",
                        help="disable CytoSPACE's default reference transcript downsampling")
    args = parser.parse_args()

    if args.output_root.exists():
        raise SystemExit(f"refusing to overwrite existing output: {args.output_root}")
    if args.estimate_cell_type_fractions == (args.cell_type_fractions is not None):
        parser.error("provide exactly one of --estimate-cell-type-fractions or --cell-type-fractions")
    if args.estimate_cell_type_fractions:
        if args.fraction_estimator_downsampling is not None:
            parser.error("--fraction-estimator-downsampling applies only to a precomputed fraction file")
        fraction_downsampling = "balanced_10000"
    else:
        if args.fraction_estimator_downsampling is None:
            parser.error("a precomputed fraction file requires its estimator downsampling declaration")
        fraction_downsampling = args.fraction_estimator_downsampling
    required_inputs = (args.spatial, args.reference, args.capacities)
    if not all(path.is_file() for path in required_inputs) or (
            args.cell_type_fractions is not None and not args.cell_type_fractions.is_file()):
        raise SystemExit("spatial, reference and capacity inputs, plus any precomputed fractions, must exist")
    estimator_runtime = None
    if args.estimate_cell_type_fractions:
        rscript = args.rscript or os.environ.get("CYTOSPACE_RSCRIPT") or shutil.which("Rscript")
        if not rscript or not Path(rscript).is_file():
            raise SystemExit("CytoSPACE Seurat 3.2.3 Rscript is unavailable; configure --rscript before export")
        estimator_runtime = inspect_official_r_runtime(rscript)
    if args.fraction_estimator_timeout_seconds < 1:
        parser.error("fraction estimator timeout must be positive")
    try:
        cytospace_source_url = verify_cytospace_installation()
        from threadpoolctl import threadpool_limits
    except (ValueError, ImportError) as exc:
        raise SystemExit(str(exc)) from exc
    if (not np.isfinite(args.memory_gib) or not np.isfinite(args.disk_gib)
            or args.memory_gib <= 0 or args.disk_gib <= 0
            or args.mapping_timeout_seconds < 1):
        parser.error("memory, disk and mapping timeout budgets must be positive")
    if not args.output_root.parent.is_dir():
        parser.error("--output-root parent directory must already exist")

    spatial_header = ad.read_h5ad(args.spatial, backed="r")
    reference_header = ad.read_h5ad(args.reference, backed="r")
    try:
        if not spatial_header.obs_names.is_unique or not spatial_header.var_names.is_unique:
            raise SystemExit("spatial observation and feature IDs must be unique")
        if not reference_header.obs_names.is_unique or not reference_header.var_names.is_unique:
            raise SystemExit("reference observation and feature IDs must be unique")
        if "spatial" not in spatial_header.obsm or args.reference_cell_type not in reference_header.obs:
            raise SystemExit("spatial coordinates and the declared reference cell-type annotation are required")
        spatial_ids = checked_axis(spatial_header.obs_names.tolist(), "spatial IDs")
        reference_ids = checked_axis(reference_header.obs_names.tolist(), "reference IDs")
        capacities, capacity_provenance = read_capacities(
            args.capacities, spatial_ids, dataset_id=args.capacity_dataset_id,
            slice_id=args.capacity_slice_id, split_id=args.capacity_split_id)
        cell_type_series = reference_header.obs[args.reference_cell_type]
        if cell_type_series.isna().any():
            raise SystemExit("reference cell-type annotation contains missing values")
        reference_types = checked_axis(cell_type_series.astype(str).unique().tolist(),
                                       "reference cell-type labels")
        if args.cell_type_fractions is not None:
            fraction_labels, fractions = read_type_fractions(args.cell_type_fractions, reference_types)
        else:
            fraction_labels, fractions = None, None
        reference_type_counts = cell_type_series.astype(str).value_counts().to_dict()
        reference_features = set(reference_header.var_names.astype(str))
        features = [str(name) for name in spatial_header.var_names if str(name) in reference_features]
        if len(features) < 2:
            raise SystemExit("at least two exact shared feature IDs are required")
        features = checked_axis(features, "shared feature IDs")
        n_spatial, n_reference = spatial_header.shape[0], reference_header.shape[0]
    finally:
        spatial_header.file.close()
        reference_header.file.close()

    total_slots = int(capacities.sum())
    input_memory = h5ad_matrix_working_bytes(args.spatial) + h5ad_matrix_working_bytes(args.reference)
    # TSV output is dense by contract, but it is written in bounded feature
    # blocks. The estimate includes block buffers plus CytoSPACE and solver
    # arrays; coefficients are conservative planning bounds, not measured RSS.
    tsv_block_memory = (16 * min(_DENSE_TSV_FEATURE_BLOCK_SIZE, len(features))
                       * (n_spatial + n_reference))
    estimate = (input_memory + tsv_block_memory
                + 256 * total_slots * total_slots
                + 128 * int((capacities > 0).sum()) * total_slots
                + 2_147_483_648)
    if estimate > args.memory_gib * 1024**3:
        raise SystemExit(f"static memory estimate {estimate} bytes exceeds declared budget")
    disk_estimate = (24 * len(features) * (n_spatial + n_reference)
                     + 16 * total_slots * total_slots
                     + 32 * int((capacities > 0).sum()) * total_slots
                     + 2_147_483_648)
    if disk_estimate > args.disk_gib * 1024**3:
        raise SystemExit(f"static output estimate {disk_estimate} bytes exceeds declared disk budget")
    if shutil.disk_usage(args.output_root.parent).free < disk_estimate:
        raise SystemExit("available output filesystem space is below the static disk estimate")

    spatial = ad.read_h5ad(args.spatial)
    reference = ad.read_h5ad(args.reference)
    input_dir = args.output_root / "upstream_inputs"
    upstream_dir = args.output_root / "upstream"
    graph_dir = args.output_root / "score_graph"
    started = time.perf_counter()
    fraction_estimator_seconds = None
    fraction_estimator_runtime = None
    captured = None
    module = None
    original_cost = original_sampler = None
    try:
        spatial_ids, reference_ids = write_upstream_inputs(
            spatial, reference, features, capacities, args.reference_cell_type,
            fraction_labels, fractions, input_dir, downsample_off=args.downsample_off)
        del spatial, reference
        gc.collect()
        if args.estimate_cell_type_fractions:
            fraction_estimator_started = time.perf_counter()
            fraction_path, fraction_estimator_runtime = run_official_fraction_estimator(
                input_dir, downsampling=fraction_downsampling,
                timeout_seconds=args.fraction_estimator_timeout_seconds,
                rscript=estimator_runtime["rscript"], runtime=estimator_runtime)
            fraction_estimator_seconds = time.perf_counter() - fraction_estimator_started
            fraction_labels, fractions = read_type_fractions(fraction_path, reference_types)
        else:
            fraction_path = args.cell_type_fractions
        type_sampling_allocation = check_unique_duplicate_sampling(
            int(capacities.sum()), fraction_labels, fractions, reference_type_counts)
        if fraction_path != input_dir / "cell_type_fractions.tsv":
            pd.DataFrame([fractions], index=["fraction"], columns=fraction_labels).to_csv(
                input_dir / "cell_type_fractions.tsv", sep="\t")
        import cytospace.cytospace as module
        captured, original_cost, original_sampler = capture_upstream(module)
        with threadpool_limits(limits=1):
            module.main_cytospace(
                scRNA_path=str(input_dir / "reference_expression.tsv"),
                cell_type_path=str(input_dir / "reference_cell_types.tsv"),
                n_cells_per_spot_path=str(input_dir / "spot_capacities.tsv"),
                st_cell_type_path=None,
                cell_type_fraction_estimation_path=str(input_dir / "cell_type_fractions.tsv"),
                st_path=str(input_dir / "spatial_expression.tsv"),
                coordinates_path=str(input_dir / "coordinates.tsv"),
                output_folder=str(upstream_dir), output_prefix="spatialmapkit_",
                mean_cell_numbers=5, downsample_off=args.downsample_off,
                scRNA_max_transcripts_per_cell=1500, solver_method="lap_CSPR",
                distance_metric=args.distance_metric, sampling_method="duplicates",
                single_cell=False, sampling_sub_spots=False,
                number_of_processors=1, seed=args.seed, plot_off=True)
    finally:
        if module is not None and original_cost is not None:
            module.calculate_cost = original_cost
            module.sample_single_cells = original_sampler

    if not captured or len(captured["cost_calls"]) != 1 or not captured["sampled_ids"]:
        raise SystemExit("CytoSPACE did not execute exactly one captured unchunked assignment")
    native_costs, location_repeat = captured["cost_calls"][0]
    sampled_ids = captured["sampled_ids"]
    if native_costs.shape[1] != len(sampled_ids) or len(sampled_ids) != total_slots:
        raise SystemExit("CytoSPACE sampled instances do not fill the exact capacity")
    rows, columns, scores = collapse_capacity_rows(native_costs, location_repeat, capacities)
    source_sampled_ids = [value[5:] if value.startswith("CELL_") else "" for value in sampled_ids]
    if any(not value for value in source_sampled_ids) or set(source_sampled_ids) - set(reference_ids):
        raise SystemExit("CytoSPACE sampled IDs do not map to the frozen source reference axis")
    reference_type_by_id = pd.read_csv(
        input_dir / "reference_cell_types.tsv", sep="\t", index_col=0)["cell_type"].astype(str).to_dict()
    sampled_by_type = {}
    sampled_source_ids_by_type = {}
    for source_id in source_sampled_ids:
        label = reference_type_by_id[source_id]
        sampled_by_type[label] = sampled_by_type.get(label, 0) + 1
        sampled_source_ids_by_type.setdefault(label, set()).add(source_id)
    expected_by_type = {
        str(label): int(allocation["requested_instances"])
        for label, allocation in type_sampling_allocation.items()
        if allocation["requested_instances"]
    }
    if sampled_by_type != expected_by_type:
        raise SystemExit("CytoSPACE sampled type instances differ from the declared type fractions")
    type_sampling_audit = {
        label: {
            **allocation,
            "sampled_instances": sampled_by_type.get(label, 0),
            "distinct_source_ids_used": len(sampled_source_ids_by_type.get(label, set())),
            "reused_instances": sampled_by_type.get(label, 0)
                - len(sampled_source_ids_by_type.get(label, set())),
        }
        for label, allocation in type_sampling_allocation.items()
    }
    if not np.array_equal(columns, np.tile(np.arange(len(source_sampled_ids)),
                                          len(rows) // len(source_sampled_ids))):
        raise SystemExit("native score columns differ from the captured sampled reference order")

    upstream_locations = pd.read_csv(upstream_dir / "spatialmapkit_assigned_locations.csv")
    if not {"OriginalCID", "SpotID"}.issubset(upstream_locations.columns):
        raise SystemExit("CytoSPACE output lacks original reference and spot IDs")
    assigned_refs = upstream_locations["OriginalCID"].astype(str).tolist()
    if (any(not value.strip() for value in assigned_refs)
            or len(assigned_refs) != total_slots or assigned_refs != source_sampled_ids):
        raise SystemExit("CytoSPACE assignment does not preserve sampled source order")
    assigned_spots = upstream_locations["SpotID"].astype(str).value_counts().to_dict()
    expected_spots = {spot_id: int(capacities[index]) for index, spot_id in enumerate(spatial_ids)
                      if capacities[index] > 0}
    if assigned_spots != expected_spots:
        raise SystemExit("CytoSPACE hard assignment does not fill the declared spot capacities")

    score_semantics = ("negative_distance" if args.distance_metric == "Euclidean" else "similarity")
    method_parameters = {
        "solver_method": "lap_CSPR", "distance_metric": args.distance_metric,
        "sampling_method": "duplicates", "single_cell": False,
        "sampling_sub_spots": False, "downsample_off": bool(args.downsample_off),
        "scRNA_max_transcripts_per_cell": 1500, "mean_cell_numbers": 5,
        "number_of_processors": 1, "thread_limit": 1, "seed": int(args.seed),
        "capacity_source": capacity_provenance["capacity_source"], "score_semantics": score_semantics,
        "capacity_input": str(args.capacities.resolve()),
        "cell_type_fraction_input": str(fraction_path.resolve()),
        "cell_type_fraction_estimator": "CytoSPACE get_cellfracs_seuratv3.R",
        "fraction_estimator_downsampling": fraction_downsampling,
        "fraction_estimator_mode": "official_pinned_runtime" if args.estimate_cell_type_fractions
                                   else "precomputed_official_output",
        "fraction_estimator_runtime": fraction_estimator_runtime,
        "fraction_estimator_seurat_version": (estimator_runtime["seurat_version"]
                                               if estimator_runtime else None),
        "fraction_estimator_seconds": fraction_estimator_seconds,
        "spatialmapkit_adapter_commit": os.environ.get("SPATIALMAPKIT_GIT_COMMIT", "unknown"),
        "spatialmapkit_adapter_worktree_dirty": os.environ.get("SPATIALMAPKIT_WORKTREE_DIRTY", "unknown"),
        "shared_features": features,
        "cell_type_fractions": {label: float(value) for label, value in zip(fraction_labels, fractions)},
        "cell_type_sampling_allocation": type_sampling_audit,
        "support": "all native costs for sampled references and positive-capacity spots",
    }
    environment = {"python": platform.python_version(), "packages": {
        "cytospace": version("cytospace"), "anndata": version("anndata"),
        "numpy": version("numpy"), "pandas": version("pandas"),
        "scipy": version("scipy"), "threadpoolctl": version("threadpoolctl"),
        "ortools": version("ortools"), "datatable": version("datatable")},
        "cytospace_source_url": cytospace_source_url}
    write_graph(graph_dir, rows=rows, scores=scores,
        spatial_ids=spatial_ids, reference_ids=reference_ids,
        sampled_ids=sampled_ids, features=features, native_costs=native_costs,
        location_repeat=location_repeat, capacities=capacities,
        capacity_provenance=capacity_provenance,
        method_parameters=method_parameters, environment=environment)
    mapping_config_path = args.output_root / "mapping_config.json"
    write_mapping_config(mapping_config_path, spatial_path=args.spatial,
        reference_path=args.reference, graph_directory=graph_dir,
        capacity_file=args.capacities, capacity_provenance=capacity_provenance,
        budget={"memory_gib": args.memory_gib, "disk_gib": args.disk_gib,
                "threads": 1, "timeout_seconds": args.mapping_timeout_seconds,
                "max_output_gib": args.disk_gib})
    result = {"status": "completed", "method_id": "CytoSPACE",
        "source_version": CYTOSPACE_COMMIT, "spatial_units": len(spatial_ids),
        "reference_cells": len(reference_ids), "sampled_reference_cells": len(sampled_ids),
        "capacity_slots": total_slots, "shared_features": len(features),
        "native_supported_edges": int(len(scores)), "truth_input_used": False,
        "capacity_source": capacity_provenance["capacity_source"],
        "capacity_provenance": capacity_provenance,
        "mapping_config": str(mapping_config_path),
        "wall_seconds": time.perf_counter() - started,
        "static_memory_estimate_bytes": int(estimate), "static_disk_estimate_bytes": int(disk_estimate),
        "resource_estimate_kind": "conservative_static_bound_not_measured_RSS",
        "claim": "official unchunked CytoSPACE costs and hard assignment captured; SpatialMapKit decoding remains a separate adaptation"}
    (args.output_root / "producer_result.json").write_text(
        json.dumps(result, indent=2, ensure_ascii=False, allow_nan=False) + "\n", encoding="utf-8")
    print(json.dumps(result, indent=2, ensure_ascii=False))


if __name__ == "__main__":
    main()
