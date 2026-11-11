"""Diagnostic figures never alter numerical segmentation/mapping outputs."""
from pathlib import Path

import numpy as np
from PIL import Image
from scipy import sparse

from .errors import ContractError


def segmentation_preview(image_path, labels_path, output_path):
    output = Path(output_path)
    if output.exists() or not output.parent.is_dir():
        raise ContractError("preview output must be new with an existing parent")
    with Image.open(image_path) as image:
        values = np.asarray(image)
    labels = sparse.load_npz(labels_path)
    if labels.shape != values.shape[:2]:
        raise ContractError("preview image and labels have different pixel geometry")
    if values.ndim == 2:
        low, high = np.percentile(values, [1, 99])
        display = np.clip((values.astype(float) - low) / max(float(high - low), 1), 0, 1)
        display = np.repeat(display[..., None], 3, axis=2)
    elif values.ndim == 3 and values.shape[2] == 3:
        display = values.astype(float) / np.iinfo(values.dtype).max if values.dtype.kind in "ui" else values.astype(float)
    else:
        raise ContractError("preview expects a 2-D grayscale or RGB image")
    from skimage.segmentation import find_boundaries
    from matplotlib.figure import Figure
    from matplotlib.backends.backend_agg import FigureCanvasAgg
    boundary = find_boundaries(labels.toarray(), mode="outer")
    overlay = display.copy()
    overlay[boundary] = [0, 1, 1]
    figure = Figure(figsize=(12, 6), layout="constrained")
    FigureCanvasAgg(figure)
    axes = figure.subplots(1, 2)
    for axis, data, title in zip(axes, (display, overlay), ("Input image", "Native boundaries · no ground truth")):
        axis.imshow(data)
        axis.set_title(title)
        axis.set_axis_off()
    figure.savefig(output, dpi=150)
    return {"status": "rendered", "output": str(output.resolve()),
            "label_values_modified": False, "claim": "visual diagnostic only, not segmentation accuracy"}
