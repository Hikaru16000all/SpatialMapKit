import json
from pathlib import Path

import numpy as np
from PIL import Image
import pytest

from spatialmapkit.errors import ContractError
from spatialmapkit.labelme_annotations import rasterize_labelme
from spatialmapkit.mcp_server import MappingTools
from spatialmapkit.operations import operation_api
from spatialmapkit.runner import run_bounded


def test_labelme_preserves_instances_and_excludes_polygon_overlap(tmp_path):
    image = tmp_path / "image.png"
    Image.new("RGB", (8, 8)).save(image)
    shapes = [{"label": "nucleus", "shape_type": "polygon", "points": points} for points in [
        [[1, 1], [4, 1], [4, 4], [1, 4]], [[3, 3], [6, 3], [6, 6], [3, 6]]]]
    annotation = tmp_path / "annotation.json"
    annotation.write_text(json.dumps({"imageWidth": 8, "imageHeight": 8, "shapes": shapes}))
    report = rasterize_labelme(image, annotation, tmp_path / "converted", label="nucleus")
    labels = np.asarray(Image.open(tmp_path / "converted/reference_labels.tif"))
    ambiguous = np.asarray(Image.open(tmp_path / "converted/ambiguous.png"))
    assert set(np.unique(labels)) == {0, 1, 2}
    assert report["ambiguous_pixels"] == int((ambiguous > 0).sum()) == 4
    shapes[1]["points"] = list(reversed(shapes[0]["points"][1:] + shapes[0]["points"][:1]))
    annotation.write_text(json.dumps({"imageWidth": 8, "imageHeight": 8, "shapes": shapes}))
    with pytest.raises(ContractError, match="duplicate"):
        rasterize_labelme(image, annotation, tmp_path / "duplicate", label="nucleus")


def test_labelme_registered_operation_is_confined_and_supervised(tmp_path, monkeypatch):
    image = tmp_path / "image.png"
    Image.new("RGB", (8, 8)).save(image)
    annotation = tmp_path / "annotation.json"
    annotation.write_text(json.dumps({"imageWidth": 8, "imageHeight": 8, "shapes": [
        {"label": "nucleus", "shape_type": "polygon", "points": [[1, 1], [4, 1], [4, 4]]}]}))
    config_path = tmp_path / "config.json"
    config_path.write_text(json.dumps({"schema_version": 1, "image": "image.png", "annotation": "annotation.json",
                                       "output": "prepared", "label": "nucleus", "memory_mib": 512}))
    api = MappingTools(tmp_path)
    inspection = api.call("inspect_operation", {"config_path": "config.json", "operation": "labelme_rasterization"})
    assert inspection["image_shape_yx"] == [8, 8]
    loader, inspector, worker = operation_api("labelme_rasterization")
    config = loader(config_path)
    monkeypatch.setenv("PYTHONPATH", str(Path(__file__).resolve().parents[1] / "src"))
    outcome = run_bounded(config_path, config, worker_module=worker, inspection=inspector(config))
    assert outcome["operation"] == "labelme_rasterization"
    assert json.loads((tmp_path / "prepared/result.json").read_text())["polygons"] == 1
    config_path.write_text(json.dumps({"schema_version": 1, "image": "../escape.png", "annotation": "annotation.json",
                                       "output": "other", "label": "nucleus"}))
    with pytest.raises(ContractError, match="escapes"):
        api.call("inspect_operation", {"config_path": "config.json", "operation": "labelme_rasterization"})
