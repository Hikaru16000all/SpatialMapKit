"""Audit source axes and paired counts for the seven GSE186078 B6 WT libraries.

This is a source-data audit only. It does not select mapping features, train a
method, or inspect the A02677B5 spatial protein values.
"""

from __future__ import annotations

import argparse
import csv
import gc
import gzip
import json
import re
from pathlib import Path

import numpy as np
from scipy import io, sparse


SAMPLES = (
    ("GSM5631537", "ZRS06_1_B6"),
    ("GSM5631540", "ZRS07_1_B6_r2"),
    ("GSM5631544", "ZRS07_5_B6_r3"),
    ("GSM5631548", "1_B6_thy_r4_111"),
    ("GSM5631549", "2_B6_thy_r4_111"),
    ("GSM5631552", "8_B6_thy_r5_111"),
    ("GSM5631553", "9_B6_thy_r5_111"),
)

TARGETS = (
    "CD24", "CD25", "CD62L", "CD54", "CD83", "CD68", "CX3CR1", "CD4",
    "CD5", "CD8a", "CD23", "CD29", "CD38", "CD45", "CD49d", "CD69",
    "CD86", "CD106", "CD19", "CD11c", "CD73", "FceRIa", "IgD", "CD36",
    "XCR1", "CD48", "CD102", "CD137", "CD43", "CD49f", "CD63", "CD11a",
    "IgM", "CD103", "CD20", "CD71", "CD41",
)


def _normalize_target(name: str) -> str:
    value = name.strip()
    if value.startswith("ADT_"):
        value = value[4:]
    value = re.sub(r"_A\d+$", "", value)
    for suffix in ("_TotalA", "_TotalSeqC"):
        if value.endswith(suffix):
            value = value[: -len(suffix)]
            break
    return value.casefold()


def _read_lines(path: Path) -> list[str]:
    with gzip.open(path, "rt", encoding="utf-8", newline="") as stream:
        return [line.rstrip("\r\n") for line in stream]


def _read_features(path: Path) -> list[tuple[str, str, str]]:
    with gzip.open(path, "rt", encoding="utf-8", newline="") as stream:
        rows = [tuple(row) for row in csv.reader(stream, delimiter="\t")]
    if not rows or any(len(row) < 3 for row in rows):
        raise ValueError(f"malformed feature table: {path.name}")
    return [(row[0], row[1], row[2]) for row in rows]


def _matrix_header(path: Path) -> tuple[int, int, int, str]:
    with gzip.open(path, "rt", encoding="ascii") as stream:
        banner = stream.readline().strip()
        comments = []
        line = stream.readline().strip()
        while line.startswith("%"):
            comments.append(line)
            line = stream.readline().strip()
        dims = tuple(int(part) for part in line.split())
    if banner != "%%MatrixMarket matrix coordinate integer general" or len(dims) != 3:
        raise ValueError(f"unexpected Matrix Market header: {path.name}")
    version = "unknown"
    for line in comments:
        if line.startswith("%metadata_json:"):
            metadata = json.loads(line.split(":", 1)[1].strip())
            version = str(metadata.get("software_version", "unknown"))
    return dims[0], dims[1], dims[2], version


def audit(matrix_dir: Path, metadata_dir: Path, output: Path, memory_mib: int,
          code_version: str) -> dict:
    project_root = Path(__file__).resolve().parents[2]
    matrix_dir, metadata_dir, output = map(
        lambda item: item.resolve(), (matrix_dir, metadata_dir, output)
    )
    if not matrix_dir.is_dir() or not metadata_dir.is_dir():
        raise ValueError("matrix and metadata directories must exist")
    if output.exists() or not output.is_relative_to(project_root):
        raise ValueError("audit output must be a new file inside the project root")

    panel_path = metadata_dir / "ProteinPanel_128_mouse_V2.list"
    with panel_path.open("r", encoding="utf-8", newline="") as stream:
        panel_rows = list(csv.DictReader(stream, delimiter="\t"))
    panel_names = [row["PIDName"] for row in panel_rows]
    if len(panel_names) != 128 or len(set(panel_names)) != 128:
        raise ValueError("official panel must contain 128 unique PIDName entries")
    target_lookup = {_normalize_target(name): name for name in TARGETS}
    if not set(target_lookup) <= {_normalize_target(name) for name in panel_names}:
        raise ValueError("candidate target list differs from the selected official panel")

    sample_reports = []
    gene_id_sets = []
    gene_id_names = []
    max_estimated_bytes = 0
    for gsm, library in SAMPLES:
        prefix = f"{gsm}_{library}"
        matrix_path = matrix_dir / f"{prefix}_matrix.mtx.gz"
        barcode_path = metadata_dir / f"{prefix}_barcodes.tsv.gz"
        feature_path = metadata_dir / f"{prefix}_features.tsv.gz"
        if not all(path.is_file() for path in (matrix_path, barcode_path, feature_path)):
            raise ValueError(f"missing source member for {gsm}")

        barcodes = _read_lines(barcode_path)
        features = _read_features(feature_path)
        if not barcodes or len(barcodes) != len(set(barcodes)):
            raise ValueError(f"empty or duplicate barcode axis for {gsm}")
        feature_ids = [row[0] for row in features]
        if len(feature_ids) != len(set(feature_ids)):
            raise ValueError(f"duplicate feature IDs for {gsm}")
        header_rows, header_cols, header_nnz, software_version = _matrix_header(matrix_path)
        if (header_rows, header_cols) != (len(features), len(barcodes)):
            raise ValueError(f"Matrix Market dimensions disagree with axes for {gsm}")
        working_estimate = header_nnz * 48
        max_estimated_bytes = max(max_estimated_bytes, working_estimate)
        if working_estimate > memory_mib * 1024**2:
            raise MemoryError(f"declared memory budget is below matrix estimate for {gsm}")

        with gzip.open(matrix_path, "rb") as stream:
            matrix = io.mmread(stream)
        if not sparse.issparse(matrix):
            raise ValueError(f"expected sparse source matrix for {gsm}")
        matrix = matrix.tocsr()
        if matrix.shape != (len(features), len(barcodes)) or matrix.nnz != header_nnz:
            raise ValueError(f"loaded matrix shape/nonzero count differs from header for {gsm}")
        values = matrix.data
        if (not np.issubdtype(values.dtype, np.integer)
                or (values.size and int(values.min()) < 0)):
            raise ValueError(f"counts must be nonnegative integers for {gsm}")

        feature_types = [row[2] for row in features]
        gene_rows = np.flatnonzero(np.asarray(feature_types) == "Gene Expression")
        antibody_rows = np.flatnonzero(np.asarray(feature_types) == "Antibody Capture")
        if not len(gene_rows) or not len(antibody_rows):
            raise ValueError(f"both measured modalities are required for {gsm}")
        gene_ids = [features[index][0] for index in gene_rows]
        gene_names = [features[index][1] for index in gene_rows]
        gene_id_sets.append(set(gene_ids))
        gene_id_names.append(dict(zip(gene_ids, gene_names)))

        gex_totals = np.asarray(matrix[gene_rows, :].sum(axis=0)).ravel()
        adt_totals = np.asarray(matrix[antibody_rows, :].sum(axis=0)).ravel()
        normalized_rows: dict[str, list[int]] = {}
        for index in antibody_rows:
            key = _normalize_target(features[index][1])
            if key in target_lookup:
                normalized_rows.setdefault(target_lookup[key], []).append(int(index))
        target_reports = {}
        for target in TARGETS:
            indices = normalized_rows.get(target, [])
            if len(indices) != 1:
                target_reports[target] = {"feature_rows": len(indices), "status": "ambiguous_or_missing"}
                continue
            row = matrix.getrow(indices[0])
            target_reports[target] = {
                "feature_id": features[indices[0]][0],
                "feature_name": features[indices[0]][1],
                "nonzero_cells": int(row.getnnz()),
                "total_count": int(row.sum()),
                "status": "measured" if row.nnz and int(row.sum()) > 0 else "zero_total",
            }

        sample_reports.append({
            "gsm": gsm,
            "library": library,
            "software_version": software_version,
            "cell_count": len(barcodes),
            "feature_count": len(features),
            "gene_feature_count": int(len(gene_rows)),
            "gene_feature_id_count": len(gene_ids),
            "antibody_feature_count": int(len(antibody_rows)),
            "matrix_nnz": int(matrix.nnz),
            "count_dtype": str(values.dtype),
            "count_min": int(values.min()) if values.size else None,
            "count_max": int(values.max()) if values.size else None,
            "rna_nonzero_cells": int(np.count_nonzero(gex_totals)),
            "adt_nonzero_cells": int(np.count_nonzero(adt_totals)),
            "zero_total_adt_cells": int(np.count_nonzero(adt_totals == 0)),
            "targets": target_reports,
        })
        del matrix, values, gex_totals, adt_totals
        gc.collect()

    common_gene_ids = set.intersection(*gene_id_sets)
    name_conflicts = sorted(
        gene_id for gene_id in common_gene_ids
        if len({mapping[gene_id] for mapping in gene_id_names}) > 1
    )
    all_targets_measured = all(
        report["targets"][target]["status"] == "measured"
        for report in sample_reports for target in TARGETS
    )
    result = {
        "schema_version": 1,
        "code_version": code_version,
        "status": "admitted_for_preparation" if all_targets_measured else "not_admitted",
        "source": "GEO GSE186078, seven B6 WT GSM libraries",
        "matrix_directory": str(matrix_dir),
        "metadata_directory": str(metadata_dir),
        "matrix_format": "Matrix Market coordinate integer general; source counts preserved",
        "sample_count": len(sample_reports),
        "barcode_count_total": sum(report["cell_count"] for report in sample_reports),
        "common_gene_id_count": len(common_gene_ids),
        "common_gene_feature_ids": sorted(common_gene_ids),
        "common_gene_feature_names": {gene_id: gene_id_names[0][gene_id]
                                       for gene_id in sorted(common_gene_ids)},
        "common_gene_name_conflict_count": len(name_conflicts),
        "common_gene_name_conflict_examples": name_conflicts[:20],
        "candidate_target_count": len(TARGETS),
        "all_candidate_targets_measured_in_every_library": all_targets_measured,
        "target_normalization": "casefold; remove ADT_ prefix, _TotalA/_TotalSeqC suffix, and trailing _A plus digits",
        "estimated_peak_sparse_working_bytes": max_estimated_bytes,
        "declared_memory_mib": memory_mib,
        "samples": sample_reports,
        "limitations": [
            "candidate target-label bridge only; clone/catalog/oligo identity is not established for all features",
            "this audit does not establish query split feasibility or mapping performance",
        ],
    }
    output.parent.mkdir(parents=True, exist_ok=True)
    output.write_text(json.dumps(result, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    return result


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("matrix_dir", type=Path)
    parser.add_argument("metadata_dir", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--memory-mib", type=int, default=2048)
    parser.add_argument("--code-version", required=True)
    args = parser.parse_args()
    report = audit(args.matrix_dir, args.metadata_dir, args.output, args.memory_mib,
                   args.code_version)
    print(json.dumps({key: report[key] for key in (
        "status", "barcode_count_total", "common_gene_id_count",
        "candidate_target_count", "all_candidate_targets_measured_in_every_library",
        "estimated_peak_sparse_working_bytes", "output",
    ) if key in report}, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
