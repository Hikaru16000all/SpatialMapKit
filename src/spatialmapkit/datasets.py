"""Small, bounded preparation helpers for original platform assets."""
import json
from pathlib import Path, PurePosixPath
import tarfile

from .errors import ContractError
from .workflow import write_json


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
