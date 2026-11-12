"""Stage existing M068 spatial data with explicit animal split-unit IDs."""
import argparse
import json
from pathlib import Path

import anndata as ad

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
    estimated = matrix_storage(source)["working_bytes"]
    if estimated > memory_mib * 1024**2:
        raise ResourceLimit("source matrix estimate exceeds the declared preparation budget")
    data = ad.read_h5ad(source, backed="r")
    try:
        if "animal_id" not in data.obs:
            raise ContractError("M068 spatial source requires animal_id")
        animals = data.obs["animal_id"].astype(str)
        if animals.isna().any() or (animals == "").any():
            raise ContractError("animal_id must contain nonempty IDs")
        selected = data.to_memory()
        selected.obs["split_unit"] = "spatial_" + animals.to_numpy()
        selected.uns = {}
        selected.layers.clear()
        selected.obsm = {"spatial": selected.obsm["spatial"]} if "spatial" in selected.obsm else {}
        selected.obsp.clear()
        selected.varm.clear()
        selected.varp.clear()
        selected.write_h5ad(output)
        report = {"status": "prepared", "source": str(source), "output": str(output),
                  "source_observations": int(data.n_obs), "feature_count": int(data.n_vars),
                  "animal_counts": {str(k): int(v) for k, v in animals.value_counts().sort_index().items()},
                  "split_unit_column": "split_unit", "mapping_truth_columns_used": [],
                  "estimated_working_bytes": int(estimated), "memory_mib": memory_mib,
                  "claim": "existing processed M068 spatial data staged only to add explicit split unit IDs"}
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
