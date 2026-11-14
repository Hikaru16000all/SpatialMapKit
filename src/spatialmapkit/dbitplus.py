"""Prepare an existing DBiTplus RNA/mxIF spot-capacity benchmark case."""
import csv
import gzip
import json
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
from scipy import sparse

from .errors import ContractError, ResourceLimit
from .matching import checked_ids
from .resources import Budget, preflight
from .workflow import code_identity, write_json

_REGISTERED_CELL_COLUMNS = {"cellLabelInImage", "spotname", "majorCT"}
_CAPACITY_COLUMNS = ["dataset_id", "slice_id", "split_id", "spot_id", "cell_count",
                     "capacity_source", "mean_cell_numbers", "pipeline_version"]
_CAPACITY_SOURCE = "same_section_registered_mxif_cell_count"
_PIPELINE_VERSION = "spatialmapkit-dbitplus-v1"


def _read_spot_axis(path):
    with gzip.open(path, "rt", encoding="utf-8-sig", newline="") as stream:
        header = next(csv.reader(stream, delimiter="\t"), None)
        if header is None or len(header) < 3:
            raise ContractError("DBiTplus matrix requires a spot ID and feature columns")
        spot_column = header[0]
        source_ids = []
        for line_number, line in enumerate(stream, start=2):
            spot_id, separator, _ = line.rstrip("\r\n").partition("\t")
            if not separator:
                raise ContractError(f"DBiTplus matrix row {line_number} has no tab-delimited feature values")
            source_ids.append(spot_id)
    return header, spot_column, checked_ids(source_ids, "DBiTplus RNA spot IDs")


def load_dbitplus_config(path):
    path = Path(path).resolve(strict=True)
    try:
        config = json.loads(path.read_text(encoding="utf-8"))
    except Exception as exc:
        raise ContractError(f"invalid DBiTplus preparation config: {exc}") from exc
    required = {"schema_version", "source_matrix", "spot_catalogue", "reference",
                "output", "dataset_id", "slice_id", "split_id", "chunk_rows", "budget"}
    allowed = required | {"registered_cells", "codex_cells"}
    if (not isinstance(config, dict) or not required <= set(config) or set(config) - allowed
            or config.get("schema_version") != 1
            or len({"registered_cells", "codex_cells"} & set(config)) != 1):
        raise ContractError("DBiTplus config has missing or unknown fields")
    cell_table_key = "registered_cells" if "registered_cells" in config else "codex_cells"
    for key in ("source_matrix", "spot_catalogue", "reference", cell_table_key, "output"):
        if not isinstance(config[key], str) or not config[key].strip():
            raise ContractError(f"DBiTplus {key} path must be a nonempty string")
        config[key] = str((path.parent / config[key]).resolve())
    config["registered_cells"] = config.pop(cell_table_key)
    for key in ("dataset_id", "slice_id", "split_id"):
        if not isinstance(config[key], str) or not config[key].strip():
            raise ContractError(f"DBiTplus {key} must be a nonempty string")
    if (not isinstance(config["chunk_rows"], int) or isinstance(config["chunk_rows"], bool)
            or not 1 <= config["chunk_rows"] <= 512):
        raise ContractError("chunk_rows must be an integer from 1 to 512")
    try:
        config["budget"] = Budget(**config["budget"]).__dict__
    except (TypeError, ValueError) as exc:
        raise ContractError(f"invalid DBiTplus resource budget: {exc}") from exc
    return config


def _read_sources(config):
    source = Path(config["source_matrix"])
    catalogue = Path(config["spot_catalogue"])
    reference_path = Path(config["reference"])
    registered_cells_path = Path(config["registered_cells"])
    if not all(path.is_file() for path in (source, catalogue, reference_path, registered_cells_path)):
        raise ContractError("DBiTplus source matrix, spot catalogue, reference and registered-cell table must exist")

    header, spot_column, source_spot_ids = _read_spot_axis(source)
    if not spot_column:
        spot_column = "__spatialmapkit_spot_id__"
        header[0] = spot_column
    if len(header) < 3 or len(header) != len(set(header)):
        raise ContractError("DBiTplus matrix requires unique spot and feature columns")
    source_features = [name for name in header[1:] if name.endswith("__transcript")]
    if not source_features:
        raise ContractError("DBiTplus source has no __transcript feature columns")
    feature_ids = checked_ids([name.rsplit("__", 1)[0] for name in source_features],
                              "DBiTplus transcript gene symbols")

    with gzip.open(catalogue, "rt", encoding="utf-8-sig", newline="") as stream:
        rows = list(csv.reader(stream))
    if len(rows) != 1:
        raise ContractError("DBiTplus spot catalogue must contain its single source grid header")
    catalogue_ids = checked_ids([value for value in rows[0] if value.strip()], "DBiTplus spot catalogue")
    expected_grid = {f"{x}x{y}" for x in range(1, 51) for y in range(1, 51)}
    if not set(catalogue_ids) <= expected_grid:
        raise ContractError("GSM9239734 DBiTplus spot catalogue contains IDs outside its 1-based 50×50 grid")
    if set(source_spot_ids) != expected_grid:
        raise ContractError("GSM9239734 DBiTplus raw RNA axis differs from its 1-based 50×50 grid")
    if not set(catalogue_ids) <= set(source_spot_ids):
        raise ContractError("DBiTplus position catalogue includes spot IDs absent from raw RNA")

    reference = ad.read_h5ad(reference_path, backed="r")
    try:
        reference_ids = checked_ids(reference.obs_names.tolist(), "DBiTplus reference cell IDs")
        reference_features = checked_ids(reference.var_names.tolist(), "DBiTplus reference features")
        if "Subset_Broad" not in reference.obs:
            raise ContractError("DBiTplus reference requires evaluator-side Subset_Broad annotations")
        reference_labels = reference.obs["Subset_Broad"].astype(str).tolist()
        if any(not label.strip() or label.lower() == "nan" for label in reference_labels):
            raise ContractError("DBiTplus reference cell-type annotations must be complete")
        reference_shape = tuple(map(int, reference.shape))
    finally:
        reference.file.close()
    reference_feature_set = set(reference_features)
    shared_features = [feature for feature in feature_ids if feature in reference_feature_set]
    if len(shared_features) < 2:
        raise ContractError("DBiTplus query and reference have fewer than two exact shared gene symbols")

    cell_table = pd.read_csv(registered_cells_path, compression="infer", usecols=sorted(_REGISTERED_CELL_COLUMNS),
                        dtype={"cellLabelInImage": "string", "spotname": "string", "majorCT": "string"})
    if cell_table[list(_REGISTERED_CELL_COLUMNS)].isna().any().any():
        raise ContractError("DBiTplus registered cell ID, spot ID and majorCT labels must be complete")
    cell_table["cellLabelInImage"] = cell_table["cellLabelInImage"].astype(str)
    cell_table["spotname"] = cell_table["spotname"].astype(str)
    cell_table["majorCT"] = cell_table["majorCT"].astype(str)
    cell_ids = checked_ids(cell_table["cellLabelInImage"].tolist(), "DBiTplus registered imaging cell IDs")
    cell_table_spots = checked_ids(cell_table["spotname"].drop_duplicates().tolist(), "DBiTplus registered cell spot IDs")
    if not set(cell_table_spots) <= set(source_spot_ids):
        raise ContractError("registered imaging spot IDs fall outside the raw DBiTplus RNA spot axis")
    if set(cell_table["majorCT"].unique()) - {"Other B cells", "Large B cells", "T cells", "NK cells",
            "Dendritic cells", "Endothelial cells", "Monocytes", "ILC", "NKT cells", "VSMC", "Macrophages"}:
        raise ContractError("DBiTplus registered-cell majorCT vocabulary differs from the reviewed source set")
    capacities = cell_table.groupby("spotname", sort=False)["cellLabelInImage"].nunique().astype(int)
    if (capacities <= 0).any() or int(capacities.sum()) != len(cell_ids):
        raise ContractError("DBiTplus registered-imaging-cell capacities are inconsistent")
    if not capacities.index.is_unique:
        raise ContractError("DBiTplus registered-imaging capacity spot IDs must be unique")
    return {"spot_column": spot_column, "source_features": source_features,
            "source_header": header,
            "feature_ids": feature_ids, "catalogue_ids": catalogue_ids,
            "source_spot_ids": source_spot_ids,
            "reference_ids": reference_ids, "reference_features": reference_features,
            "reference_labels": reference_labels, "reference_shape": reference_shape,
            "shared_features": shared_features, "registered_cells": cell_table,
            "capacities": capacities, "n_registered_cells": len(cell_ids)}


def inspect_dbitplus(config):
    output = Path(config["output"])
    if output.exists() or not output.parent.is_dir():
        raise ContractError("DBiTplus output must be new and its parent directory must exist")
    metadata = _read_sources(config)
    n_catalogue = len(metadata["source_spot_ids"])
    n_mapped_spots = len(metadata["capacities"])
    if n_mapped_spots >= n_catalogue:
        raise ContractError("DBiTplus registered-imaging coverage is expected to be a strict subset of the RNA grid")
    if metadata["capacities"].index.size != n_mapped_spots:
        raise ContractError("DBiTplus capacity axis is invalid")
    feature_count = len(metadata["source_features"])
    chunk_bytes = config["chunk_rows"] * (feature_count + 1) * 8
    sparse_matrix_bound = n_mapped_spots * feature_count * 12
    working_estimate = int(chunk_bytes + 3 * sparse_matrix_bound + 512 * 1024**2)
    max_output_estimate = int(n_mapped_spots * feature_count * 12 + 512 * 1024**2)
    budget = Budget(**config["budget"])
    resources = preflight(working_estimate, budget, output.parent)
    if max_output_estimate > budget.max_output_gib * 1024**3:
        raise ResourceLimit("DBiTplus output estimate exceeds the declared maximum output size")
    return {"status": "passed", "operation": "dbitplus_prepare", **resources,
            "source_spots": n_catalogue, "position_catalogue_spots": len(metadata["catalogue_ids"]),
            "registered_imaging_spots": n_mapped_spots,
            "rna_spots_without_registered_imaging_cell_records": n_catalogue - n_mapped_spots,
            "source_transcript_features": feature_count,
            "exact_shared_gene_symbols": len(metadata["shared_features"]),
            "reference_shape": list(metadata["reference_shape"]),
            "registered_imaging_cells": metadata["n_registered_cells"],
            "spatial_imaging_platform": "CellScape mxIF",
            "capacity_sum": int(metadata["capacities"].sum()),
            "capacity_mean": float(metadata["capacities"].mean()),
            "estimated_output_bytes": max_output_estimate,
            "truth_separation": "CellScape mxIF count-only capacities feed mapping; cell-type labels go only to evaluator truth",
            "identity_truth": False,
            "claim": "resource and source-alignment preflight only; no mapping or accuracy result"}


def _reference_major_label(label):
    if label.startswith("B_"):
        return "Other B cells"
    if label.startswith("T_"):
        return "T cells"
    if label == "NK" or label.startswith("NK "):
        return "NK cells"
    if label == "NKT":
        return "NKT cells"
    if label.startswith("DC_"):
        return "Dendritic cells"
    if label.startswith("Endo_"):
        return "Endothelial cells"
    if label.startswith("Macrophages_"):
        return "Macrophages"
    if label in {"Monocytes", "ILC", "VSMC"}:
        return label
    return None


def execute_dbitplus(config):
    inspection = inspect_dbitplus(config)
    metadata = _read_sources(config)
    output = Path(config["output"])
    output.mkdir()
    (output / "mapping_inputs").mkdir()
    (output / "evaluator_only").mkdir()
    write_json(output / "run_config.json", dict(config, code_version=code_identity()))
    write_json(output / "preflight.json", inspection)

    capacities = metadata["capacities"]
    selected_ids = set(capacities.index.astype(str))
    source_features = metadata["source_features"]
    symbols = metadata["feature_ids"]
    usecols = [metadata["spot_column"], *source_features]
    matrix_blocks, query_ids, source_ids = [], [], []
    for chunk in pd.read_csv(config["source_matrix"], sep="\t", compression="infer",
                             header=0, names=metadata["source_header"],
                             usecols=usecols, chunksize=config["chunk_rows"]):
        chunk_ids = chunk[metadata["spot_column"]].astype(str).tolist()
        source_ids.extend(chunk_ids)
        values = chunk.loc[:, source_features].to_numpy(copy=False)
        if not np.issubdtype(values.dtype, np.number) or not np.isfinite(values).all():
            raise ContractError("DBiTplus raw transcript counts must be finite numeric values")
        if (values < 0).any() or not np.equal(values, np.floor(values)).all():
            raise ContractError("DBiTplus raw transcript counts must be nonnegative integers")
        selected_rows = [index for index, spot_id in enumerate(chunk_ids) if spot_id in selected_ids]
        if selected_rows:
            kept = sparse.csr_matrix(values[selected_rows])
            kept_ids = [chunk_ids[index] for index in selected_rows]
            matrix_blocks.append(kept)
            query_ids.extend(kept_ids)
    source_ids = checked_ids(source_ids, "DBiTplus RNA spot IDs")
    if set(source_ids) != set(metadata["source_spot_ids"]):
        raise ContractError("DBiTplus RNA spot IDs changed between preflight and import")
    if set(query_ids) != selected_ids or len(query_ids) != len(selected_ids):
        raise ContractError("DBiTplus RNA/registered-imaging overlap does not form a complete unique query axis")
    query_matrix = sparse.vstack(matrix_blocks, format="csr")
    if query_matrix.shape != (len(query_ids), len(source_features)):
        raise ContractError("DBiTplus sparse expression dimensions do not match source axes")
    shared_feature_set = set(metadata["shared_features"])
    shared_positions = [index for index, symbol in enumerate(symbols) if symbol in shared_feature_set]
    if np.any(np.asarray(query_matrix[:, shared_positions].sum(axis=1)).ravel() <= 0):
        raise ContractError("DBiTplus query includes a spot with zero counts on the exact shared gene-symbol axis")

    grid_coordinates = []
    grid_x, grid_y = [], []
    for spot_id in query_ids:
        parts = spot_id.split("x")
        if len(parts) != 2 or not all(part.isdigit() for part in parts):
            raise ContractError("DBiTplus spot IDs must encode source grid coordinates as XxY")
        x_value, y_value = map(int, parts)
        grid_x.append(x_value)
        grid_y.append(y_value)
        grid_coordinates.append((x_value, y_value))
    obs = pd.DataFrame({"source_grid_x": grid_x, "source_grid_y": grid_y}, index=query_ids)
    var = pd.DataFrame({"source_feature_id": source_features,
                        "feature_type": ["transcript"] * len(source_features)}, index=symbols)
    spatial = ad.AnnData(query_matrix, obs=obs, var=var)
    spatial.obsm["spatial"] = np.asarray(grid_coordinates, dtype=np.float64)
    spatial.uns["spatialmapkit_source"] = {
        "dataset_id": config["dataset_id"], "source": "GSE308167 GSM9239734 raw expmat",
        "feature_policy": "retain only source __transcript columns; expose base source gene symbol as var_names; preserve original source column in var.source_feature_id",
        "coordinate_policy": "parse source spot ID XxY into one-based source grid indices; no micron calibration or image transform claimed",
        "query_domain": "exact spot-ID intersection with registered CellScape mxIF cells; unmatched RNA-only spots remain outside this mapping case",
        "evaluator_truth_access": False}
    spatial_path = output / "mapping_inputs" / "spatial.h5ad"
    spatial.write_h5ad(spatial_path, compression="gzip")

    mean_capacity = float(capacities.mean())
    with (output / "mapping_inputs" / "capacity.csv").open("w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=_CAPACITY_COLUMNS)
        writer.writeheader()
        for spot_id in query_ids:
            writer.writerow({"dataset_id": config["dataset_id"], "slice_id": config["slice_id"],
                "split_id": config["split_id"], "spot_id": spot_id,
                "cell_count": int(capacities.loc[spot_id]), "capacity_source": _CAPACITY_SOURCE,
                "mean_cell_numbers": f"{mean_capacity:.12g}", "pipeline_version": _PIPELINE_VERSION})

    registered_cells = metadata["registered_cells"].copy()
    reference_labels = {cell_id: _reference_major_label(label)
                        for cell_id, label in zip(metadata["reference_ids"], metadata["reference_labels"])
                        if _reference_major_label(label) is not None}
    common_labels = set(reference_labels.values()) & set(registered_cells["majorCT"].unique())
    excluded_major = sorted(set(registered_cells["majorCT"]) - common_labels)
    if not common_labels:
        raise ContractError("DBiTplus has no shared broad cell-type labels for auxiliary evaluation")
    registered_cells = registered_cells[registered_cells["majorCT"].isin(common_labels)]
    proportions = {}
    for spot_id, labels in registered_cells.groupby("spotname", sort=False)["majorCT"]:
        counts = labels.value_counts().sort_index()
        total = int(counts.sum())
        if total:
            proportions[str(spot_id)] = {str(label): float(count / total)
                                         for label, count in counts.items()}
    truth = {"label_kind": "cell_type", "spatial_label_proportions": proportions,
             "reference_labels": reference_labels}
    write_json(output / "evaluator_only" / "label_truth.json", truth)

    written = ad.read_h5ad(spatial_path, backed="r")
    try:
        axes_match = (written.obs_names.tolist() == query_ids
                      and written.var_names.tolist() == list(symbols)
                      and written.shape == query_matrix.shape)
        values_match = axes_match
        if values_match:
            for start in range(0, query_matrix.shape[0], config["chunk_rows"]):
                end = min(start + config["chunk_rows"], query_matrix.shape[0])
                saved_block = sparse.csr_matrix(written.X[start:end])
                source_block = query_matrix[start:end]
                if not np.array_equal(saved_block.toarray(), source_block.toarray()):
                    values_match = False
                    break
        if not values_match:
            raise ContractError("DBiTplus mapping H5AD failed exact source count/axis roundtrip")
    finally:
        written.file.close()
    source_common_cells = int(metadata["registered_cells"]["majorCT"].isin(common_labels).sum())
    report = {"status": "completed", "operation": "dbitplus_prepare",
        "dataset_id": config["dataset_id"], "slice_id": config["slice_id"],
        "source_rna_spots": len(source_ids), "position_catalogue_spots": len(metadata["catalogue_ids"]),
        "mapping_query_spots": len(query_ids),
        "rna_spots_without_registered_imaging_cells": len(source_ids) - len(query_ids),
        "source_transcript_features": len(symbols), "exact_shared_gene_symbols": len(metadata["shared_features"]),
        "reference_cells": len(metadata["reference_ids"]), "reference_features": len(metadata["reference_features"]),
        "registered_imaging_cells": metadata["n_registered_cells"],
        "spatial_imaging_platform": "CellScape mxIF",
        "registered_cell_table_source_filename": Path(config["registered_cells"]).name,
        "capacity_sum": int(capacities.sum()),
        "capacity_mean": mean_capacity, "capacity_min": int(capacities.min()),
        "capacity_max": int(capacities.max()), "label_truth_spots": len(proportions),
        "label_truth_common_categories": sorted(common_labels),
        "registered_cells_in_common_category_domain": source_common_cells,
        "registered_cells_excluded_from_label_composition": metadata["n_registered_cells"] - source_common_cells,
        "excluded_registered_cell_majorCT_categories": excluded_major,
        "mapping_h5ad_exact_source_roundtrip": True,
        "mapping_input_contains_cell_type_labels": False,
        "capacity_provenance": _CAPACITY_SOURCE,
        "label_crosswalk": {"B_*": "Other B cells", "T_*": "T cells", "NK or NK *": "NK cells",
            "NKT": "NKT cells", "DC_*": "Dendritic cells", "Endo_*": "Endothelial cells",
            "Macrophages_*": "Macrophages", "Monocytes": "Monocytes", "ILC": "ILC", "VSMC": "VSMC"},
        "truth_separation": "cell-count capacities are mapping inputs; registered CellScape labels are stored only in evaluator_only/label_truth.json",
        "limitations": ["no direct spatial cell identity truth", "label evaluation uses broad crosswalk from reference Subset_Broad to CellScape majorCT",
            "unmatched registered-cell categories are omitted from JSD and reported", "RNA spots without registered imaging cells are not mapped",
            "coordinates are source grid indices without micrometer calibration", "no reference paired protein matrix is provided"],
        "estimated_working_bytes": inspection["estimated_working_bytes"],
        "code_version": code_identity()}
    write_json(output / "source_audit.json", report)
    write_json(output / "result.json", report)
    return report
