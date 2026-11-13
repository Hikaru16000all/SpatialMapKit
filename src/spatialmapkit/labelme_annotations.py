"""Convert explicitly selected LabelMe polygons to instance-evaluation inputs."""
import json
import math
from pathlib import Path

import numpy as np
from PIL import Image, ImageDraw

from .errors import ContractError, ResourceLimit
from .workflow import code_identity, write_json


def rasterize_labelme(image_path, annotation_path, output, *, label, memory_mib=512):
    """Rasterize nuclear polygons; mark every multiply annotated pixel ambiguous."""
    image_path, annotation_path, output = map(Path, (image_path, annotation_path, output))
    if not isinstance(label, str) or not label.strip():
        raise ContractError("an explicit nonempty annotation label is required")
    if not isinstance(memory_mib, int) or isinstance(memory_mib, bool) or memory_mib <= 0:
        raise ContractError("memory_mib must be a positive integer")
    if output.exists() or not output.parent.is_dir():
        raise ContractError("annotation output must be new and its parent must exist")
    with Image.open(image_path) as image:
        width, height = image.size
    estimated = width * height * 32 + annotation_path.stat().st_size * 8 + 128 * 1024**2
    if estimated > memory_mib * 1024**2:
        raise ResourceLimit("LabelMe rasterization estimate exceeds declared memory_mib")
    with annotation_path.open(encoding="utf-8") as stream:
        annotation = json.load(stream)
    if (annotation.get("imageWidth"), annotation.get("imageHeight")) != (width, height):
        raise ContractError("LabelMe annotation dimensions differ from the supplied image")
    shapes = annotation.get("shapes")
    if not isinstance(shapes, list) or not shapes:
        raise ContractError("LabelMe shapes must be a nonempty list")
    labels = np.zeros((height, width), dtype=np.int32)
    ambiguous = np.zeros((height, width), dtype=bool)
    seen = set()
    for instance_id, shape in enumerate(shapes, 1):
        if not isinstance(shape, dict) or shape.get("label") != label or shape.get("shape_type") != "polygon":
            raise ContractError("all annotations must have the selected label and polygon type")
        points = shape.get("points")
        if not isinstance(points, list) or len(points) < 3:
            raise ContractError("polygon must contain at least three points")
        try:
            points = tuple((float(point[0]), float(point[1])) for point in points if len(point) == 2)
        except (TypeError, ValueError, IndexError) as exc:
            raise ContractError("polygon coordinates must be numeric x/y pairs") from exc
        if (len(points) < 3 or len(points) != len(shape["points"]) or
                any(not math.isfinite(x) or not math.isfinite(y) or x < 0 or y < 0 or x >= width or y >= height
                    for x, y in points)):
            raise ContractError("polygon coordinates must be finite and within the image")
        # The same polygon can start at any vertex and can use either orientation.
        reverse = points[::-1]
        canonical = min(*(points[i:] + points[:i] for i in range(len(points))),
                        *(reverse[i:] + reverse[:i] for i in range(len(points))))
        if canonical in seen:
            raise ContractError("duplicate annotation polygon")
        seen.add(canonical)
        x0, y0 = math.floor(min(x for x, _ in points)), math.floor(min(y for _, y in points))
        x1, y1 = math.ceil(max(x for x, _ in points)), math.ceil(max(y for _, y in points))
        x1, y1 = min(x1, width - 1), min(y1, height - 1)
        tile = Image.new("1", (x1 - x0 + 1, y1 - y0 + 1))
        ImageDraw.Draw(tile).polygon([(x - x0, y - y0) for x, y in points], fill=1)
        region = np.asarray(tile, dtype=bool)
        existing = labels[y0:y1 + 1, x0:x1 + 1]
        ambiguous[y0:y1 + 1, x0:x1 + 1] |= region & (existing != 0)
        existing[region & (existing == 0)] = instance_id
    output.mkdir()
    Image.fromarray(labels, mode="I").save(output / "reference_labels.tif")
    Image.fromarray(ambiguous.astype(np.uint8) * 255, mode="L").save(output / "ambiguous.png")
    result = {"status": "completed", "image": str(image_path), "annotation": str(annotation_path),
              "selected_label": label, "width": width, "height": height, "polygons": len(shapes),
              "ambiguous_pixels": int(ambiguous.sum()), "overlap_policy": "exclude from evaluation",
              "rasterization": "Pillow ImageDraw polygon on source pixel coordinates",
              "estimated_working_bytes": estimated,
              "code_version": code_identity()}
    write_json(output / "provenance.json", result)
    return result
