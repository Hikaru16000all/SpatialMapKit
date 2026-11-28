"""Exploratory Visium spot aggregation of precomputed image labels."""
from pathlib import Path
import csv
import gzip
import json
import math

import numpy as np
from scipy import sparse
from scipy.spatial import cKDTree

from . import __version__
from .errors import ContractError, ResourceLimit


def estimate_visium_spot_capacity(labels_path, positions_path, scalefactors_path, output_path,
                                  *, dataset_id, slice_id, split_id, memory_mib=512,
                                  centroids_path=None, segmentation_manifest_path=None):
    """Estimate per-spot counts from a label image or segmented-object centroids."""
    labels_file = Path(labels_path) if labels_path is not None else None
    centroids_file = Path(centroids_path) if centroids_path is not None else None
    positions_file, scale_file, output_file = Path(positions_path), Path(scalefactors_path), Path(output_path)
    segmentation_manifest = (Path(segmentation_manifest_path)
                              if segmentation_manifest_path is not None else None)
    manifest_file = output_file.with_suffix(output_file.suffix + ".manifest.json")
    if output_file.exists() or not output_file.parent.is_dir():
        raise ContractError("capacity output must be a new file in an existing directory")
    if manifest_file.exists():
        raise ContractError("capacity manifest already exists; choose a new output path")
    if (labels_file is None) == (centroids_file is None):
        raise ContractError("provide exactly one of labels or centroids")
    required_files = [positions_file, scale_file, labels_file or centroids_file]
    if segmentation_manifest is not None:
        required_files.append(segmentation_manifest)
    if not all(path.is_file() for path in required_files):
        raise ContractError("segmentation input, positions and scalefactors files must exist")
    if segmentation_manifest is not None:
        source_metadata = json.loads(segmentation_manifest.read_text(encoding="utf-8"))
        if not isinstance(source_metadata, dict):
            raise ContractError("segmentation manifest must contain a JSON object")
    else:
        source_metadata = None
    if not isinstance(memory_mib, int) or isinstance(memory_mib, bool) or memory_mib < 64:
        raise ContractError("memory budget must be at least 64 MiB")
    labels = None
    if labels_file is not None:
        labels = sparse.load_npz(labels_file).tocsr()
        labels.sum_duplicates()
        labels.eliminate_zeros()
        if labels.ndim != 2 or not np.issubdtype(labels.dtype, np.integer) or (labels.data < 0).any():
            raise ContractError("segmentation labels must be a nonnegative integer image")
    factors = json.loads(scale_file.read_text(encoding="utf-8"))
    diameter = factors.get("spot_diameter_fullres")
    if not isinstance(diameter, (int, float)) or not math.isfinite(diameter) or diameter <= 0:
        raise ContractError("scalefactors must declare a positive spot diameter")
    with positions_file.open(newline="", encoding="utf-8-sig") as stream:
        first = stream.readline()
        stream.seek(0)
        fields = ["barcode", "in_tissue", "array_row", "array_col",
                  "pxl_row_in_fullres", "pxl_col_in_fullres"]
        rows = list(csv.DictReader(stream)) if first.lstrip().startswith("barcode,") else [
            dict(zip(fields, item)) for item in csv.reader(stream)]
    spots = [row for row in rows if int(row["in_tissue"]) == 1]
    if not spots:
        raise ContractError("no in-tissue spots are available")
    centers = np.asarray([[float(row["pxl_col_in_fullres"]), float(row["pxl_row_in_fullres"])]
                          for row in spots])
    if not np.isfinite(centers).all():
        raise ContractError("spot coordinates must be finite")
    tree = cKDTree(centers)
    if centroids_file is not None:
        opener = gzip.open if centroids_file.suffix == ".gz" else open
        with opener(centroids_file, "rt", newline="", encoding="utf-8-sig") as stream:
            reader = csv.DictReader(stream)
            if not {"x", "y"}.issubset(reader.fieldnames or []):
                raise ContractError("centroid table must contain x and y columns")
            points, object_ids = [], set()
            has_id = "nucleus_id" in reader.fieldnames
            for line_number, row in enumerate(reader, start=2):
                try:
                    x, y = float(row["x"]), float(row["y"])
                    object_id = row["nucleus_id"] if has_id else str(line_number)
                except (TypeError, ValueError) as exc:
                    raise ContractError(f"invalid centroid row {line_number}") from exc
                if not np.isfinite([x, y]).all() or not object_id or object_id in object_ids:
                    raise ContractError(f"invalid or duplicate nucleus_id at centroid row {line_number}")
                object_ids.add(object_id)
                points.append((x, y))
        centroids = np.asarray(points, dtype=np.float64).reshape((-1, 2))
        object_count = len(points)
        estimate = int(centroids.nbytes + object_count * 48 + len(spots) * 128 + 64 * 1024**2)
    else:
        object_ids = np.unique(labels.data)
        object_ids = object_ids[object_ids > 0]
        object_count = len(object_ids)
        block_nnz = min(labels.nnz, min(32, labels.shape[0]) * labels.shape[1])
        estimate = int(labels.data.nbytes + labels.indices.nbytes + labels.indptr.nbytes
                       + object_count * 32 + block_nnz * 24
                       + len(spots) * 128 + 64 * 1024**2)
    if estimate > memory_mib * 1024**2:
        raise ResourceLimit("capacity estimation exceeds the declared memory budget")
    counts = np.zeros(len(spots), dtype=np.int64)
    radius, assigned = float(diameter) / 2.0, 0
    if centroids_file is not None:
        distances, indices = tree.query(centroids, distance_upper_bound=radius)
        accepted = np.isfinite(distances) & (indices < len(spots))
        np.add.at(counts, indices[accepted], 1)
        assigned = int(accepted.sum())
    elif len(object_ids):
        sum_x = np.zeros(object_count, dtype=np.float64)
        sum_y = np.zeros(object_count, dtype=np.float64)
        pixel_counts = np.zeros(object_count, dtype=np.int64)
        for row_start in range(0, labels.shape[0], 32):
            row_end = min(labels.shape[0], row_start + 32)
            data_start, data_end = labels.indptr[row_start], labels.indptr[row_end]
            block_labels = labels.data[data_start:data_end]
            if not len(block_labels):
                continue
            block_rows = np.repeat(np.arange(row_start, row_end, dtype=np.int64),
                                   np.diff(labels.indptr[row_start:row_end + 1]))
            object_indices = np.searchsorted(object_ids, block_labels)
            sum_x += np.bincount(object_indices, weights=labels.indices[data_start:data_end],
                                 minlength=object_count)
            sum_y += np.bincount(object_indices, weights=block_rows, minlength=object_count)
            pixel_counts += np.bincount(object_indices, minlength=object_count)
        centroids = np.column_stack((sum_x / pixel_counts, sum_y / pixel_counts))
        distances, indices = tree.query(centroids, distance_upper_bound=radius)
        accepted = np.isfinite(distances) & (indices < len(spots))
        np.add.at(counts, indices[accepted], 1)
        assigned = int(accepted.sum())
    with output_file.open("w", newline="", encoding="utf-8") as stream:
        writer = csv.writer(stream)
        writer.writerow(["dataset_id", "slice_id", "split_id", "spot_id", "cell_count",
                         "capacity_source", "mean_cell_numbers", "pipeline_version"])
        for row, count in zip(spots, counts):
            writer.writerow([dataset_id, slice_id, split_id, row.get("barcode", ""), int(count),
                             "image_estimate", "not_applicable", f"spatialmapkit-{__version__}"])
    manifest = {
        "schema_version": 1, "status": "completed",
        "operation": "estimate_visium_spot_capacity",
        "dataset_id": dataset_id, "slice_id": slice_id, "split_id": split_id,
        "capacity_source": "image_estimate",
        "segmentation_input_kind": "centroid_table" if centroids_file is not None else "sparse_label_image",
        "segmentation_input": str((centroids_file or labels_file).resolve()),
        "positions_input": str(positions_file.resolve()),
        "scalefactors_input": str(scale_file.resolve()),
        "segmentation_manifest_input": (str(segmentation_manifest.resolve())
                                         if segmentation_manifest is not None else None),
        "segmentation_metadata": source_metadata,
        "coordinate_system": "Space Ranger full-resolution pixel x/y",
        "assignment_rule": "nearest in-tissue spot within half spot_diameter_fullres; each object counted at most once",
        "spot_diameter_fullres": float(diameter), "spots": len(spots),
        "segmented_objects": object_count, "assigned_objects": assigned,
        "unassigned_objects": object_count - assigned,
        "zero_capacity_spots": int((counts == 0).sum()),
        "total_capacity": int(counts.sum()), "truth_used": False,
        "memory_budget_mib": memory_mib, "estimated_working_bytes": estimate,
        "capacity_table": str(output_file.resolve()),
        "claim": "image-derived capacity estimate; not independent cell-count truth or cell identity",
    }
    manifest_file.write_text(json.dumps(manifest, indent=2, ensure_ascii=False) + "\n",
                             encoding="utf-8")
    return {"status": "completed", "spots": len(spots), "segmented_objects": object_count,
            "assigned_objects": assigned, "unassigned_objects": object_count - assigned,
            "total_capacity": int(counts.sum()), "capacity_source": "image_estimate",
            "estimated_working_bytes": estimate, "output": str(output_file),
            "manifest": str(manifest_file)}


def evaluate_visium_spot_labels(labels_path, positions_path, scalefactors_path, output_path,
                                 *, block_spots=128, memory_mib=512):
    """Summarize label overlap per source spot without densifying the image mask.

    Counts objects intersecting the nominal circular spot footprint and labels
    at each source centroid. This is exploratory spatial association only; it
    does not estimate segmentation accuracy or cell truth.
    """
    labels_file, positions_file = Path(labels_path), Path(positions_path)
    scale_file, output_file = Path(scalefactors_path), Path(output_path)
    if output_file.exists() or not output_file.parent.is_dir():
        raise ContractError("spot-label report output must be new and its parent must exist")
    if not all(path.is_file() for path in (labels_file, positions_file, scale_file)):
        raise ContractError("labels, positions and scalefactors files must exist")
    if not isinstance(block_spots, int) or isinstance(block_spots, bool) or block_spots < 1:
        raise ContractError("block_spots must be a positive integer")
    if not isinstance(memory_mib, int) or isinstance(memory_mib, bool) or memory_mib < 64:
        raise ContractError("memory budget must be an integer of at least 64 MiB")
    labels = sparse.load_npz(labels_file).tocsr()
    if len(labels.shape) != 2 or not np.issubdtype(labels.dtype, np.integer) or (labels.data < 0).any():
        raise ContractError("labels must be a nonnegative integer sparse 2-D matrix")
    factors = json.loads(scale_file.read_text(encoding="utf-8"))
    diameter = factors.get("spot_diameter_fullres")
    if not isinstance(diameter, (int, float)) or not math.isfinite(diameter) or diameter <= 0:
        raise ContractError("scalefactors must declare a positive spot_diameter_fullres")
    # CSR plus a bounded row-window makes the image scan sparse and predictable.
    estimated = int(labels.data.nbytes + labels.indices.nbytes + labels.indptr.nbytes
                    + min(labels.shape[0], math.ceil(diameter) + 2) * labels.shape[1] * 8
                    + block_spots * 4096 + positions_file.stat().st_size * 8 + 64 * 1024**2)
    if estimated > memory_mib * 1024**2:
        raise ResourceLimit("spot-label aggregation estimate exceeds declared memory budget")
    with positions_file.open(newline="", encoding="utf-8-sig") as stream:
        first = stream.readline()
        stream.seek(0)
        expected = ["barcode", "in_tissue", "array_row", "array_col", "pxl_row_in_fullres", "pxl_col_in_fullres"]
        if first.lstrip().startswith("barcode,"):
            reader = csv.DictReader(stream)
            if not {"in_tissue", "pxl_row_in_fullres", "pxl_col_in_fullres"}.issubset(reader.fieldnames or []):
                raise ContractError("positions file must have Space Ranger full-resolution pixel columns")
            rows = list(reader)
        else:
            reader = csv.reader(stream)
            rows = []
            for fields in reader:
                if len(fields) != len(expected):
                    raise ContractError("headerless Space Ranger tissue_positions_list.csv must have six columns")
                rows.append(dict(zip(expected, fields)))
    radius = diameter / 2.0
    y = np.asarray([float(row["pxl_row_in_fullres"]) for row in rows], dtype=np.float64)
    x = np.asarray([float(row["pxl_col_in_fullres"]) for row in rows], dtype=np.float64)
    in_tissue = np.asarray([int(row["in_tissue"]) == 1 for row in rows], dtype=bool)
    if not np.isfinite(x).all() or not np.isfinite(y).all():
        raise ContractError("spot coordinates must be finite")
    if y.min(initial=0) < 0 or x.min(initial=0) < 0 or y.max(initial=0) >= labels.shape[0] or x.max(initial=0) >= labels.shape[1]:
        raise ContractError("spot coordinates fall outside the segmentation label image")
    # Pixel-center inclusion approximates the nominal circle without allocating
    # a dense spot-by-image tensor. A label is counted once per spot.
    offsets = np.arange(-math.ceil(radius), math.ceil(radius) + 1, dtype=np.int64)
    dy, dx = np.meshgrid(offsets, offsets, indexing="ij")
    circle = (dx * dx + dy * dy) <= radius * radius
    dy, dx = dy[circle], dx[circle]
    report_rows = []
    for start in range(0, len(rows), block_spots):
        for index in range(start, min(len(rows), start + block_spots)):
            cy, cx = int(round(y[index])), int(round(x[index]))
            rr, cc = cy + dy, cx + dx
            valid = (rr >= 0) & (rr < labels.shape[0]) & (cc >= 0) & (cc < labels.shape[1])
            vals = labels[rr[valid], cc[valid]].A1
            positive = vals[vals > 0]
            ids, counts = np.unique(positive, return_counts=True)
            report_rows.append({
                "spot_id": rows[index].get("barcode", rows[index].get("barcode_id", str(index))),
                "in_tissue": bool(in_tissue[index]),
                "centroid_label": int(labels[cy, cx]),
                "objects_intersecting_nominal_spot": int(ids.size),
                "labelled_pixels_in_nominal_spot": int(positive.size),
                "nominal_circle_pixels_in_image": int(valid.sum()),
                "labelled_pixel_fraction": float(positive.size / max(1, valid.sum())),
                "largest_object_pixel_fraction": float(counts.max() / max(1, valid.sum())) if counts.size else 0.0,
            })
    tissue = [row for row in report_rows if row["in_tissue"]]
    summary = {
        "schema_version": 1,
        "status": "completed",
        "operation": "exploratory_visium_segmentation_spot_aggregation",
        "label_shape_yx": list(labels.shape),
        "spot_diameter_fullres_pixels": float(diameter),
        "spots_total": len(report_rows),
        "spots_in_tissue": len(tissue),
        "in_tissue_spots_with_centroid_label": sum(row["centroid_label"] > 0 for row in tissue),
        "in_tissue_spots_with_any_label": sum(row["labelled_pixels_in_nominal_spot"] > 0 for row in tissue),
        "in_tissue_spots_with_multiple_objects": sum(row["objects_intersecting_nominal_spot"] > 1 for row in tissue),
        "mean_labelled_pixel_fraction_in_tissue": float(np.mean([row["labelled_pixel_fraction"] for row in tissue])) if tissue else None,
        "estimated_working_bytes": estimated,
        "memory_budget_mib": memory_mib,
        "block_spots": block_spots,
        "truth_used": False,
        "claim": "spatial overlap diagnostic only; no segmentation accuracy, cell identity, or biological truth claim",
        "spots": report_rows,
    }
    output_file.write_text(json.dumps(summary, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    return {key: value for key, value in summary.items() if key != "spots"}
