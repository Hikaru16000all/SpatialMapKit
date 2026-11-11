"""Small, bounded preparation helpers for original platform assets."""
import json
from pathlib import Path, PurePosixPath
import tarfile
import shutil
import zipfile

from .errors import ContractError
from .workflow import write_json


def stage_xenium_assets(archive_path, output_directory, *, dataset_id, max_unpacked_mib=512):
    """Stage original cell counts/metadata/boundaries, explicitly excluding image/molecule layers."""
    archive, output = Path(archive_path).resolve(), Path(output_directory).resolve()
    if not archive.is_file() or output.exists() or not dataset_id:
        raise ContractError("archive must exist, dataset ID required and staging output must be new")
    if not isinstance(max_unpacked_mib, int) or isinstance(max_unpacked_mib, bool) or max_unpacked_mib <= 0:
        raise ContractError("max_unpacked_mib must be a positive integer")
    required = {"experiment.xenium", "cell_feature_matrix.h5", "cells.parquet", "cells.zarr.zip",
                "cell_boundaries.parquet", "nucleus_boundaries.parquet"}
    with zipfile.ZipFile(archive) as handle:
        selected = [item for item in handle.infolist() if item.filename in required]
        if len(selected) != len(required) or {item.filename for item in selected} != required:
            raise ContractError("Xenium archive lacks required unique cell-stage members")
        if any(item.is_dir() or (item.external_attr >> 16) & 0o170000 == 0o120000 for item in selected):
            raise ContractError("Xenium selected archive members must be regular files")
        total = sum(item.file_size for item in selected)
        if total > max_unpacked_mib * 1024**2:
            raise ContractError("Xenium cell-stage archive exceeds unpacked budget")
        specs_member = next(item for item in selected if item.filename == "experiment.xenium")
        if specs_member.file_size > 1024**2:
            raise ContractError("Xenium metadata exceeds 1 MiB")
        specs = json.loads(handle.read(specs_member))
        export_version = specs.get("analysis_sw_version")
        if not isinstance(export_version, str) or not export_version:
            raise ContractError("Xenium source lacks analysis_sw_version; do not infer export version")
        output.mkdir(parents=True)
        for item in selected:
            with handle.open(item) as source, (output / item.filename).open("xb") as target:
                shutil.copyfileobj(source, target, length=1024**2)
    config = {"schema_version": 1, "platform": "xenium", "source": str(output),
        "output": str(output.with_name(output.name + "_imported")), "dataset_id": dataset_id,
        "export_version": export_version, "spatial_unit": "cell", "coordinate_unit": "micrometer",
        "coordinate_system": "xenium_native_cell_centroids", "estimated_memory_gib": 4,
        "reader_options": {"cells_boundaries": True, "nucleus_boundaries": True,
            "cells_labels": False, "nucleus_labels": False, "cells_as_circles": False,
            "transcripts": False, "morphology_mip": False, "morphology_focus": False,
            "aligned_images": False, "cells_table": True, "gex_only": True},
        "save_spatialdata": True,
        "budget": {"memory_gib": 6, "disk_gib": 0.1, "threads": 1, "timeout_seconds": 600, "max_output_gib": 2}}
    write_json(output / "import.json", config)
    provenance = {"archive": str(archive), "unpacked_bytes": total, "dataset_id": dataset_id,
        "export_version": export_version, "archive_member_names": sorted(required),
        "source_files_modified": False, "selection": "full cell RNA matrix, metadata and source polygon boundaries",
        "omitted_layers": ["images", "transcripts", "raster_label_loading"], "cells_subsampled": False}
    write_json(output / "source_assets.json", provenance)
    return {"status": "staged", "config": str(output / "import.json"), **provenance}


def stage_visium_assets(counts_file, spatial_archive, output_directory, *, dataset_id, export_version,
                        max_unpacked_mib=128):
    """Unpack spatial assets; reference the existing count matrix without copying it."""
    counts, archive, output = Path(counts_file).resolve(), Path(spatial_archive).resolve(), Path(output_directory).resolve()
    if not counts.is_file() or not archive.is_file() or output.exists():
        raise ContractError("counts/archive must exist and staging output must be new")
    if not isinstance(max_unpacked_mib, int) or max_unpacked_mib <= 0:
        raise ContractError("max_unpacked_mib must be positive")
    if not dataset_id or not export_version:
        raise ContractError("dataset ID and declared export schema/version required")
    with tarfile.open(archive, "r:gz") as handle:
        members = handle.getmembers()
        total = 0
        for member in members:
            path = PurePosixPath(member.name)
            if (path.is_absolute() or ".." in path.parts or not path.parts or path.parts[0] != "spatial"
                    or not (member.isfile() or member.isdir()) or "\\" in member.name):
                raise ContractError("archive contains an unsafe/non-spatial member")
            total += member.size
        if total > max_unpacked_mib * 1024**2:
            raise ContractError("spatial archive exceeds declared unpacked budget")
        names = {member.name.rstrip("/") for member in members}
        if "spatial/scalefactors_json.json" not in names or not ({"spatial/tissue_positions.csv", "spatial/tissue_positions_list.csv"} & names):
            raise ContractError("Visium spatial archive lacks positions/scalefactors")
        output.mkdir(parents=True)
        handle.extractall(output, members=members, filter="data")
    # A path reference is intentional; no new duplicate of the large count file.
    config = {"schema_version": 1, "platform": "visium", "source": str(output),
        "output": str(output.with_name(output.name + "_imported")), "dataset_id": dataset_id,
        "export_version": export_version, "spatial_unit": "spot", "coordinate_unit": "pixel",
        "coordinate_system": "full_resolution_image_pixels", "estimated_memory_gib": 2,
        "reader_options": {"counts_file": counts.as_posix()}, "save_spatialdata": True,
        "budget": {"memory_gib": 4, "disk_gib": 0.05, "threads": 1, "timeout_seconds": 300, "max_output_gib": 2}}
    write_json(output / "import.json", config)
    provenance = {"counts_file": str(counts), "spatial_archive": str(archive), "counts_copied": False,
        "unpacked_bytes": total, "dataset_id": dataset_id, "export_version": export_version,
        "source_files_modified": False, "archive_member_names": sorted(names)}
    write_json(output / "source_assets.json", provenance)
    return {"status": "staged", "config": str(output / "import.json"), **provenance}
