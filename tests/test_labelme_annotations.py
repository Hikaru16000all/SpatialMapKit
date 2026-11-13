import json

import numpy as np
from PIL import Image
import pytest

from spatialmapkit.errors import ContractError
from spatialmapkit.labelme_annotations import rasterize_labelme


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
