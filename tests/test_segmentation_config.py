import json

import pytest
from PIL import Image

from spatialmapkit.errors import ContractError
from spatialmapkit.segmentation import inspect_segmentation, load_segmentation_config


def test_segmentation_requires_explicit_units_and_valid_tiling(tmp_path):
    config = {"schema_version": 1, "image": "image.png", "output": "out", "dataset_id": "sample",
              "model": "2D_versatile_he", "coordinate_system": "image", "coordinate_unit": "pixel"}
    path = tmp_path / "config.json"
    path.write_text(json.dumps(config))
    assert load_segmentation_config(path)["block_size"] == 4096
    for update in ({"coordinate_unit": "micrometer"}, {"model": "unknown"}, {"block_size": 200}, {"prob_thresh": 2}):
        path.write_text(json.dumps(dict(config, **update)))
        with pytest.raises(ContractError):
            load_segmentation_config(path)


def test_segmentation_preflight_rejects_block_larger_than_image(tmp_path, monkeypatch):
    image_path = tmp_path / "small.png"
    Image.new("RGB", (512, 512)).save(image_path)
    config = {"image": str(image_path), "output": str(tmp_path / "out"),
              "model": "2D_versatile_he", "block_size": 1024, "budget": {}}
    versions = {"bin2cell": "0.3.5", "stardist": "0.9.2", "csbdeep": "0.8.2", "tensorflow-cpu": "2.18.0"}
    monkeypatch.setattr("spatialmapkit.segmentation.version", versions.get)
    with pytest.raises(ContractError, match="block_size must not exceed"):
        inspect_segmentation(config)
