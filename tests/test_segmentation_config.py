import json

import pytest

from spatialmapkit.errors import ContractError
from spatialmapkit.segmentation import load_segmentation_config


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
