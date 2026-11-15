import json
import zipfile
import pytest
from spatialmapkit.errors import ContractError
from spatialmapkit.mcp_server import MappingTools
from spatialmapkit.xenium_image_stage import execute_image_stage, load_image_stage_config


def test_stage_one_explicit_image_and_refuse_arbitrary_member(tmp_path):
    archive = tmp_path / "source.zip"
    with zipfile.ZipFile(archive, "w") as z:
        z.writestr("morphology_focus.ome.tif", b"example image")
        z.writestr("other.txt", b"not selected")
    config = {"schema_version": 1, "archive": "source.zip", "output": "staged",
              "image": "morphology_focus.ome.tif", "budget": {"memory_gib": 1, "disk_gib": .1}}
    (tmp_path / "config.json").write_text(json.dumps(config))
    assert MappingTools(tmp_path).call("inspect_operation", {"config_path": "config.json", "operation": "xenium_image_stage"})["unpacked_bytes"] == 13
    result = execute_image_stage(load_image_stage_config(tmp_path / "config.json"))
    assert (tmp_path / "staged/morphology_focus.ome.tif").read_bytes() == b"example image"
    assert result["image_registration_verified"] is False
    config["image"] = "../other.txt"
    (tmp_path / "config.json").write_text(json.dumps(config))
    with pytest.raises(ContractError):
        load_image_stage_config(tmp_path / "config.json")
