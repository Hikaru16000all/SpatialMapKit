import io
import tarfile
import json
import zipfile

import pytest

from spatialmapkit.datasets import stage_visium_assets, stage_xenium_assets
from spatialmapkit.errors import ContractError


def test_unsafe_archive_rejected_before_creating_output(tmp_path):
    counts = tmp_path / "counts.h5"
    counts.write_bytes(b"not opened by staging")
    archive = tmp_path / "unsafe.tar.gz"
    with tarfile.open(archive, "w:gz") as handle:
        member = tarfile.TarInfo("../escape.txt")
        member.size = 1
        handle.addfile(member, io.BytesIO(b"x"))
    with pytest.raises(ContractError, match="unsafe"):
        stage_visium_assets(counts, archive, tmp_path / "stage", dataset_id="data", export_version="test")
    assert not (tmp_path / "stage").exists()


def test_xenium_stage_retains_explicit_native_subset_and_source_version(tmp_path):
    archive = tmp_path / "xenium.zip"
    names = ["cell_feature_matrix.h5", "cells.parquet", "cells.zarr.zip",
             "cell_boundaries.parquet", "nucleus_boundaries.parquet"]
    with zipfile.ZipFile(archive, "w") as handle:
        handle.writestr("experiment.xenium", json.dumps({"analysis_sw_version": "xenium-test"}))
        for name in names:
            handle.writestr(name, b"original member")
        handle.writestr("../escape.txt", b"omitted")
        handle.writestr("morphology.ome.tif", b"omitted")
    output = tmp_path / "staged"
    result = stage_xenium_assets(archive, output, dataset_id="example")
    assert result["export_version"] == "xenium-test" and result["cells_subsampled"] is False
    assert not (output / "morphology.ome.tif").exists() and not (tmp_path / "escape.txt").exists()
    for name in names:
        assert (output / name).read_bytes() == b"original member"
    config = json.loads((output / "import.json").read_text(encoding="utf-8"))
    assert config["reader_options"]["transcripts"] is False
    assert config["reader_options"]["cells_boundaries"] is True
    with pytest.raises(ContractError, match="new"):
        stage_xenium_assets(archive, output, dataset_id="example")


def test_xenium_stage_rejects_missing_members_before_writing(tmp_path):
    archive = tmp_path / "missing.zip"
    with zipfile.ZipFile(archive, "w") as handle:
        handle.writestr("experiment.xenium", "{}")
    with pytest.raises(ContractError, match="unique"):
        stage_xenium_assets(archive, tmp_path / "staged", dataset_id="example")
    assert not (tmp_path / "staged").exists()
