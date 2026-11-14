"""Prepare a paired RNA/protein reference from an explicit 10x MTX cohort."""

import gzip
import json
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
from scipy import io, sparse
from threadpoolctl import threadpool_limits

from .errors import ContractError, ResourceLimit
from .matching import checked_ids
from .resources import Budget, preflight
from .workflow import code_identity, write_json


def load_cohort_config(path):
    path = Path(path).resolve()
    config = json.loads(path.read_text(encoding="utf-8"))
    expected = {"schema_version", "samples", "rna_feature_ids", "protein_feature_ids", "output", "budget"}
    expected_cohort = expected | {"cohort_metadata"}
    audit_expected = expected | {"reference", "audit_report"}
    if (not isinstance(config, dict) or config.get("schema_version") != 1
            or set(config) not in (expected, expected_cohort, audit_expected,
                                    expected | {"protein_feature_sources"},
                                    expected_cohort | {"protein_feature_sources"})):
        raise ContractError("paired cohort config requires schema 1, source axes, output and budget")
    if not isinstance(config["samples"], list) or not config["samples"]:
        raise ContractError("samples must be a nonempty ordered list")
    sample_ids = []
    resolved = []
    for item in config["samples"]:
        if not isinstance(item, dict) or set(item) != {"sample_id", "source"}:
            raise ContractError("each sample requires only sample_id and source")
        if not isinstance(item["sample_id"], str) or not item["sample_id"].strip():
            raise ContractError("sample_id must be a nonempty source identifier")
        sample_ids.append(item["sample_id"])
        source = Path(item["source"])
        resolved.append({"sample_id": item["sample_id"], "source": str((path.parent / source).resolve())})
    if len(sample_ids) != len(set(sample_ids)):
        raise ContractError("sample IDs must be unique")
    config["samples"] = resolved
    for key in ("rna_feature_ids", "protein_feature_ids"):
        values = config[key]
        if (not isinstance(values, list) or not values
                or any(not isinstance(value, str) or not value for value in values)
                or len(values) != len(set(values))):
            raise ContractError(f"{key} must be a nonempty ordered list of unique feature IDs")
    if "audit_report" in config:
        config["audit_report"] = str((path.parent / config["audit_report"]).resolve())
    config["output"] = str((path.parent / config["output"]).resolve())
    if "reference" in config:
        config["reference"] = str((path.parent / config["reference"]).resolve())
    if not isinstance(config["budget"], dict):
        raise ContractError("budget must be an object")
    metadata = config.get("cohort_metadata")
    if metadata is not None and not isinstance(metadata, dict):
        raise ContractError("cohort_metadata must be an object")
    links = config.get("protein_feature_sources")
    if links is not None and not isinstance(links, dict):
        raise ContractError("protein_feature_sources must map each sample ID to source feature IDs")
    if links is not None:
        for sample in resolved:
            mapping = links.get(sample["sample_id"])
            if (not isinstance(mapping, dict) or set(mapping) != set(config["protein_feature_ids"])
                    or any(not isinstance(value, str) or not value for value in mapping.values())
                    or len(set(mapping.values())) != len(mapping)):
                raise ContractError(f"protein feature source map is incomplete or ambiguous for {sample['sample_id']}")
        if set(links) != set(sample_ids):
            raise ContractError("protein feature source maps must match the declared sample list")
    Budget(**config["budget"])
    return config


def _inspect_sources(config):
    output = Path(config["output"])
    if output.exists() or not output.parent.is_dir():
        raise ContractError("cohort output must be new under an existing parent")
    rna_axis = list(config["rna_feature_ids"])
    protein_axis = list(config["protein_feature_ids"])
    total_cells = 0
    max_source_estimate = 0
    selected_nnz_estimate = 0
    sources = []
    rna_names_by_id = {key: set() for key in rna_axis}
    protein_names_by_id = {key: set() for key in protein_axis}
    for sample in config["samples"]:
        source = Path(sample["source"])
        members = [source / name for name in ("matrix.mtx.gz", "features.tsv.gz", "barcodes.tsv.gz")]
        if not source.is_dir() or any(not item.is_file() for item in members):
            raise ContractError(f"incomplete source matrix directory for {sample['sample_id']}")
        with gzip.open(members[0], "rt", encoding="ascii") as stream:
            banner = stream.readline().strip().lower()
            line = next((line for line in stream if not line.startswith("%")), "")
        try:
            features, cells, entries = map(int, line.split())
        except ValueError as exc:
            raise ContractError("invalid Matrix Market dimensions") from exc
        if banner != "%%matrixmarket matrix coordinate integer general" or min(features, cells) <= 0 or entries < 0:
            raise ContractError("source must be a positive-sized integer coordinate Matrix Market matrix")
        feature_table = pd.read_csv(members[1], sep="\t", header=None, dtype=str, keep_default_na=False)
        barcodes = pd.read_csv(members[2], sep="\t", header=None, dtype=str, keep_default_na=False)[0].tolist()
        if feature_table.shape != (features, 3) or len(barcodes) != cells:
            raise ContractError(f"source axes disagree with Matrix Market dimensions for {sample['sample_id']}")
        ids, names, kinds = (feature_table[index].tolist() for index in range(3))
        checked_ids(ids, f"{sample['sample_id']} feature IDs")
        checked_ids(barcodes, f"{sample['sample_id']} barcodes")
        gene_ids = [ident for ident, kind in zip(ids, kinds) if kind == "Gene Expression"]
        protein_ids = [ident for ident, kind in zip(ids, kinds) if kind == "Antibody Capture"]
        source_protein_ids = config.get("protein_feature_sources", {}).get(sample["sample_id"],
                                                                           {key: key for key in protein_axis})
        if not set(rna_axis) <= set(gene_ids) or not set(source_protein_ids.values()) <= set(protein_ids):
            raise ContractError(f"declared feature axes are not measured in {sample['sample_id']}")
        name_by_id = dict(zip(ids, names))
        max_source_estimate = max(max_source_estimate,
            entries * 64 + (features + cells) * 256 + 256 * 1024**2)
        selected_nnz_estimate += min(entries, cells * (len(rna_axis) + len(protein_axis)))
        total_cells += cells
        for feature_id in rna_axis:
            rna_names_by_id[feature_id].add(name_by_id[feature_id])
        if "protein_feature_sources" not in config:
            for feature_id in protein_axis:
                protein_names_by_id[feature_id].add(name_by_id[feature_id])
        sources.append({"sample_id": sample["sample_id"], "source": str(source.resolve()),
                        "features": features, "cells": cells, "entries": entries})
    for names in rna_names_by_id.values():
        if len(names) != 1:
            raise ContractError("declared shared RNA feature IDs have conflicting display names")
    if "protein_feature_sources" not in config:
        for names in protein_names_by_id.values():
            if len(names) != 1:
                raise ContractError("declared shared protein feature IDs have conflicting display names")
    budget = Budget(**config["budget"])
    projected_bytes = selected_nnz_estimate * 32 + total_cells * 256
    estimate = max_source_estimate + projected_bytes + 512 * 1024**2
    resources = preflight(estimate, budget, output.parent)
    output_estimate = selected_nnz_estimate * 16 + total_cells * 256 + 256 * 1024**2
    if output_estimate > budget.max_output_gib * 1024**3:
        raise ResourceLimit("paired cohort output estimate exceeds declared maximum")
    if resources["free_disk_bytes"] < output_estimate + budget.disk_gib * 1024**3:
        raise ResourceLimit("insufficient disk for projected cohort output and reserve")
    return {"sources": sources, "cells": total_cells, "rna_features": len(rna_axis),
            "protein_features": len(protein_axis), "estimated_output_bytes": output_estimate,
            "rna_feature_names": {key: next(iter(names)) for key, names in rna_names_by_id.items()},
            "protein_feature_names": ({key: next(iter(names)) for key, names in protein_names_by_id.items()}
                                       if "protein_feature_sources" not in config else
                                       {key: key for key in protein_axis}),
            "resource_preflight": resources}


def inspect_cohort(config):
    result = _inspect_sources(config)
    result.pop("rna_feature_names", None)
    result.pop("protein_feature_names", None)
    return dict(result, operation="paired_cohort_prepare",
                claim="preflight only; cross-sample IDs are namespaced algorithmic units, not true spatial cell identities")


def prepare_paired_cohort(config):
    inspection = _inspect_sources(config)
    output = Path(config["output"])
    output.mkdir()
    sample_ids, rna_blocks, protein_blocks, obs_rows = [], [], [], []
    rna_axis, protein_axis = config["rna_feature_ids"], config["protein_feature_ids"]
    try:
        for sample in inspection["sources"]:
            source = Path(sample["source"])
            feature_table = pd.read_csv(source / "features.tsv.gz", sep="\t", header=None,
                                        dtype=str, keep_default_na=False)
            barcode_ids = pd.read_csv(source / "barcodes.tsv.gz", sep="\t", header=None,
                                      dtype=str, keep_default_na=False)[0].tolist()
            ids, names, kinds = (feature_table[index].tolist() for index in range(3))
            sample_protein_sources = config.get("protein_feature_sources", {}).get(sample["sample_id"],
                                                                                    {key: key for key in protein_axis})
            positions = {feature_id: index for index, (feature_id, kind) in enumerate(zip(ids, kinds))
                         if (kind == "Gene Expression" and feature_id in rna_axis)
                         or (kind == "Antibody Capture" and feature_id in sample_protein_sources.values())}
            selected = [positions[key] for key in rna_axis] + [positions[sample_protein_sources[key]] for key in protein_axis]
            with gzip.open(source / "matrix.mtx.gz", "rb") as stream:
                with threadpool_limits(limits=1):
                    matrix = sparse.csr_matrix(io.mmread(stream).T)
            if matrix.shape != (len(barcode_ids), len(ids)):
                raise ContractError(f"matrix shape changed since preflight for {sample['sample_id']}")
            if not np.issubdtype(matrix.data.dtype, np.integer) or (matrix.data.size and matrix.data.min() < 0):
                raise ContractError(f"source counts must remain nonnegative integers for {sample['sample_id']}")
            projected = matrix[:, selected].tocsr()
            del matrix
            split = len(rna_axis)
            rna_blocks.append(projected[:, :split])
            protein_blocks.append(projected[:, split:])
            namespaced = [f"{sample['sample_id']}:{barcode}" for barcode in barcode_ids]
            checked_ids(namespaced, f"{sample['sample_id']} namespaced cell IDs")
            sample_ids.extend(namespaced)
            obs_rows.extend({"source_sample_id": sample["sample_id"], "source_barcode": barcode}
                            for barcode in barcode_ids)
        checked_ids(sample_ids, "cohort cell IDs")
        rna_matrix = sparse.vstack(rna_blocks, format="csr")
        protein_matrix = sparse.vstack(protein_blocks, format="csr")
        obs = pd.DataFrame(obs_rows, index=sample_ids)
        del rna_blocks, protein_blocks
        for assay, feature_ids, matrix in (("rna", rna_axis, rna_matrix),
                                           ("protein", protein_axis, protein_matrix)):
            var = pd.DataFrame({"source_name": [inspection[f"{assay}_feature_names"][feature_id]
                                                   for feature_id in feature_ids]},
                                index=feature_ids)
            adata = ad.AnnData(matrix, obs=obs.copy(), var=var)
            target = output / f"reference_{assay}.h5ad"
            adata.write_h5ad(target)
            backed = ad.read_h5ad(target, backed="r")
            try:
                if backed.obs_names.tolist() != sample_ids or backed.var_names.tolist() != feature_ids:
                    raise ContractError(f"written {assay} axes differ from declared source axes")
                for start in range(0, len(sample_ids), 256):
                    stop = min(start + 256, len(sample_ids))
                    actual = sparse.csr_matrix(backed.X[start:stop])
                    expected = matrix[start:stop]
                    if (actual.shape != expected.shape or actual.nnz != expected.nnz
                            or (actual != expected).nnz):
                        raise ContractError(f"written {assay} values differ from projected source counts")
            finally:
                backed.file.close()
        result = {"schema_version": 1, "status": "completed", "operation": "paired_cohort_prepare",
                  "code_version": code_identity(), "sample_count": len(inspection["sources"]),
                  "cells": len(sample_ids), "rna_features": len(rna_axis),
                  "protein_features": len(protein_axis), "namespaced_ids_unique": True,
                  "sample_membership_retained": True, "complete_axis_and_value_roundtrip": True,
                  "spatial_or_donor_pairing_verified": False,
                  "identity_semantics": "sample-namespaced algorithmic reference unit; not true cross-sample spatial identity",
                  "sources": inspection["sources"]}
        return result
    except Exception as exc:
        write_json(output / "failure.json", {"status": "failed", "error_type": type(exc).__name__,
                                              "message": str(exc)})
        raise


def audit_paired_cohort(config):
    inspection = _inspect_sources(dict(config, output=str(Path(config["audit_report"]).parent /
                                                        (Path(config["audit_report"]).name + ".source-preflight"))))
    output = Path(config["reference"]).resolve()
    report_path = Path(config["audit_report"]).resolve()
    if not output.is_dir() or report_path.exists() or not report_path.parent.is_dir():
        raise ContractError("cohort audit requires an existing reference and a new report path")
    results = {}
    for assay in ("rna", "protein"):
        data = ad.read_h5ad(output / f"reference_{assay}.h5ad", backed="r")
        try:
            ids = data.obs_names.tolist()
            var_ids = data.var_names.tolist()
            if var_ids != config["rna_feature_ids" if assay == "rna" else "protein_feature_ids"]:
                raise ContractError(f"{assay} feature axis differs from cohort contract")
            if ids != [f"{sample['sample_id']}:{barcode}" for sample in inspection["sources"]
                       for barcode in pd.read_csv(Path(sample["source"]) / "barcodes.tsv.gz", sep="\t",
                                                  header=None, dtype=str, keep_default_na=False)[0].tolist()]:
                raise ContractError("cohort namespaced cell axis differs from source order")
            results[assay] = {"cells": data.n_obs, "features": data.n_vars,
                              "source_samples": [], "all_values_exact": True}
            start = 0
            for sample in inspection["sources"]:
                source = Path(sample["source"])
                features = pd.read_csv(source / "features.tsv.gz", sep="\t", header=None,
                                       dtype=str, keep_default_na=False)
                barcodes = pd.read_csv(source / "barcodes.tsv.gz", sep="\t", header=None,
                                       dtype=str, keep_default_na=False)[0].tolist()
                feature_ids, kinds = features[0].tolist(), features[2].tolist()
                requested = config["rna_feature_ids"] if assay == "rna" else config["protein_feature_ids"]
                sample_links = config.get("protein_feature_sources", {}).get(sample["sample_id"],
                                                                             {key: key for key in config["protein_feature_ids"]})
                source_axis = requested if assay == "rna" else [sample_links[key] for key in requested]
                feature_positions = {ident: index for index, (ident, kind) in enumerate(zip(feature_ids, kinds))
                                     if ident in source_axis and kind == ("Gene Expression" if assay == "rna" else "Antibody Capture")}
                selected = [feature_positions[feature_id] for feature_id in source_axis]
                with gzip.open(source / "matrix.mtx.gz", "rb") as stream:
                    with threadpool_limits(limits=1):
                        original = sparse.csr_matrix(io.mmread(stream).T)[:, selected].tocsr()
                actual = sparse.csr_matrix(data.X[start:start + len(barcodes)])
                if actual.shape != original.shape or actual.nnz != original.nnz or (actual != original).nnz:
                    raise ContractError(f"{assay} values differ from original source for {sample['sample_id']}")
                results[assay]["source_samples"].append({"sample_id": sample["sample_id"],
                    "cells": len(barcodes), "exact_count_values": True})
                start += len(barcodes)
        finally:
            data.file.close()
    report = {"schema_version": 1, "status": "passed", "operation": "paired_cohort_audit",
              "code_version": code_identity(), "assays": results,
              "source_axes_and_all_selected_values_exact": True,
              "spatial_or_donor_pairing_verified": False,
              "identity_semantics": "sample-namespaced algorithmic reference unit; not true cross-sample spatial identity"}
    return report
