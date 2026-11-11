import io
import tarfile

import pytest

from spatialmapkit.datasets import stage_visium_assets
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
