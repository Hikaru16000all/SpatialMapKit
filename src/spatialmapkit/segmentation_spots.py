"""Exploratory Visium spot aggregation of precomputed image labels."""
from pathlib import Path
import csv
import json
import math

import numpy as np
from scipy import sparse
from scipy.spatial import cKDTree

from .errors import ContractError, ResourceLimit


def estimate_visium_spot_capacity(labels_path, positions_path, scalefactors_path, output_path,
                                  *, dataset_id, slice_id, split_id, memory_mib=512):
    """Assign each segmented object to at most one in-tissue spot by its centroid."""
    labels_file, positions_file = Path(labels_path), Path(positions_path)
    scale_file, output_file = Path(scalefactors_path), Path(output_path)
    if output_file.exists() or not output_file.parent.is_dir():
        raise ContractError("capacity output must be a new file in an existing directory")
    if not all(path.is_file() for path in (labels_file, positions_file, scale_file)):
        raise ContractError("labels, positions and scalefactors files must exist")
    if not isinstance(memory_mib, int) or isinstance(memory_mib, bool) or memory_mib < 64:
        raise ContractError("memory budget must be at least 64 MiB")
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
        if first.lstrip().startswith("barcode,"):
            rows = list(csv.DictReader(stream))
        else:
            rows = [dict(zip(fields, item)) for item in csv.reader(stream)]
    spots = [row for row in rows if int(row["in_tissue"]) == 1]
    if not spots:
        raise ContractError("no in-tissue spots are available")
    centers = np.asarray([[float(row["pxl_col_in_fullres"]),
                           float(row["pxl_row_in_fullres"])] for row in spots])
    if not np.isfinite(centers).all():
        raise ContractError("spot coordinates must be finite")
    tree = cKDTree(centers)
    # Estimate the per-object accumulator from the label count; the CSR scan
    # below avoids materializing an additional nnz-sized coordinate matrix.
    object_ids = np.unique(labels.data)
    object_ids = object_ids[object_ids > 0]
    estimate = int(labels.data.nbytes + labels.indices.nbytes + labels.indptr.nbytes
                   + len(object_ids) * 64 + len(spots) * 128 + 64 * 1024**2)
    if estimate > memory_mib * 1024**2:
        raise ResourceLimit("capacity estimation exceeds the declared memory budget")
    counts = np.zeros(len(spots), dtype=np.int64)
    assigned = 0
    radius = float(diameter) / 2.0
    if len(object_ids):
        coordinates = {}
        for y in range(labels.shape[0]):
            start, end = labels.indptr[y], labels.indptr[y + 1]
            for x, value in zip(labels.indices[start:end], labels.data[start:end]):
                if value > 0:
                    point = coordinates.setdefault(int(value), [0.0, 0.0, 0])
                    point[0] += float(x)
                    point[1] += float(y)
                    point[2] += 1
        centroids = np.asarray([[point[0] / point[2], point[1] / point[2]]
                                for point in coordinates.values()])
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
                             "image_estimate", "not_applicable", "spatialmapkit-0.1.0"])
    return {"status": "completed", "spots": len(spots), "segmented_objects": len(object_ids),
            "assigned_objects": assigned, "unassigned_objects": len(object_ids) - assigned,
            "total_capacity": int(counts.sum()), "capacity_source": "image_estimate",
            "estimated_working_bytes": estimate, "output": str(output_file)}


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
