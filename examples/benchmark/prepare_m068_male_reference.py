"""Materialize the existing male M068 reference with split units for split prep.

This is data preparation only. It reads no annotations and does not train a
mapping method. The downstream prepare-split-data command removes all obs
columns except the frozen split unit and replicate ID before mapping.
"""
import argparse
import json
from pathlib import Path

import anndata as ad
import numpy as np

from spatialmapkit.data import matrix_storage
from spatialmapkit.errors import ContractError, ResourceLimit


def prepare(source_path, output_path, audit_path, *, memory_mib=8192):
    source, output, audit = map(lambda value: Path(value).resolve(),
                                (source_path, output_path, audit_path))
    project_root = Path(__file__).resolve().parents[3]
    if not source.is_file() or output.exists() or audit.exists():
        raise ContractError("source must exist and output/audit paths must be new")
    if (output.parent != audit.parent or not output.parent.is_dir()
            or not output.is_relative_to(project_root) or not audit.is_relative_to(project_root)):
        raise ContractError("output and audit must share an existing directory inside the project root")
    if not isinstance(memory_mib, int) or isinstance(memory_mib, bool) or memory_mib <= 0:
        raise ContractError("memory_mib must be a positive integer")
    estimated = matrix_storage(source)["working_bytes"]
    if estimated > memory_mib * 1024**2:
        raise ResourceLimit("source matrix estimate exceeds the declared preparation budget")

    data = ad.read_h5ad(source, backed="r")
    try:
        if not {"sex", "replicate"} <= set(data.obs.columns):
            raise ContractError("M068 source requires sex and replicate columns")
        sexes = data.obs["sex"].astype(str)
        replicates = data.obs["replicate"].astype(str)
        keep = (sexes == "Male") & replicates.isin({"4", "5", "6"})
        counts = replicates[keep].value_counts().sort_index().to_dict()
        if set(counts) != {"4", "5", "6"} or not all(count > 0 for count in counts.values()):
            raise ContractError("expected male reference replicates 4, 5 and 6")
        selected = data[keep.to_numpy(), :].to_memory()
        selected.obs["split_unit"] = "reference_" + selected.obs["replicate"].astype(str)
        if selected.n_obs != int(keep.sum()) or not np.array_equal(
                selected.obs_names.to_numpy(), data.obs_names[keep.to_numpy()].to_numpy()):
            raise ContractError("materialized reference IDs differ from the declared male replicate rows")
        selected.uns["spatialmapkit_m068_reference_subset"] = {
            "source": str(source), "filter": "sex == Male and replicate in {4,5,6}",
            "replicate_cell_counts": {str(key): int(value) for key, value in counts.items()},
            "source_cell_count": int(data.n_obs), "selected_cell_count": int(selected.n_obs),
            "feature_count": int(data.n_vars), "selection_columns": ["sex", "replicate"],
            "mapping_truth_columns_used": [],
            "claim": "existing processed reference subset for frozen animal split preparation"}
        selected.write_h5ad(output)
        report = {"status": "prepared", "source": str(source), "output": str(output),
            "selection": "sex == Male and replicate in {4,5,6}",
            "replicate_cell_counts": {str(key): int(value) for key, value in counts.items()},
            "source_cell_count": int(data.n_obs), "selected_cell_count": int(selected.n_obs),
            "feature_count": int(data.n_vars), "selection_columns": ["sex", "replicate"],
            "mapping_truth_columns_used": [], "estimated_working_bytes": int(estimated),
            "memory_mib": memory_mib,
            "downstream_policy": "prepare-split-data retains split_unit and replicate only; other obs/uns/layers are excluded"}
    finally:
        data.file.close()
    audit.write_text(json.dumps(report, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    return report


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("audit", type=Path)
    parser.add_argument("--memory-mib", type=int, default=8192)
    args = parser.parse_args()
    print(json.dumps(prepare(args.source, args.output, args.audit, memory_mib=args.memory_mib),
                     ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
