"""Diagnostic figures never alter numerical segmentation/mapping outputs."""
from pathlib import Path

import numpy as np
from PIL import Image
from scipy import sparse

from .errors import ContractError

MAX_COMPRESSED_PREVIEW_DECODE_BYTES = 512 * 1024**2


def segmentation_preview(image_path, labels_path, output_path, *, roi=None, display_max_side=1600):
    output = Path(output_path)
    if output.exists() or not output.parent.is_dir():
        raise ContractError("preview output must be new with an existing parent")
    labels = sparse.load_npz(labels_path)
    image_array = None
    try:
        import tifffile
        image_array = tifffile.memmap(image_path, mode="r")
    except (ImportError, OSError, ValueError):
        pass
    if image_array is None:
        max_pixels = Image.MAX_IMAGE_PIXELS
        try:
            # The caller explicitly supplies this microscopy image. The ROI
            # below remains bounded; Pillow's generic pixel guard rejects
            # valid large compressed TIFFs before that crop can be decoded.
            Image.MAX_IMAGE_PIXELS = None
            with Image.open(image_path) as image:
                width, height = image.size
                if labels.shape != (height, width):
                    raise ContractError("preview image and labels have different pixel geometry")
                bytes_per_pixel = {"1": 0.125, "L": 1, "P": 1, "I;16": 2,
                    "I": 4, "F": 4, "LA": 2, "RGB": 3, "RGBA": 4,
                    "RGBa": 4, "CMYK": 4}.get(image.mode, max(1, len(image.getbands())) * 4)
                if width * height * bytes_per_pixel > MAX_COMPRESSED_PREVIEW_DECODE_BYTES:
                    raise ContractError("compressed preview image exceeds the 512 MiB decode budget")
                bounds = (0, 0, width, height) if roi is None else tuple(roi)
                if (len(bounds) != 4 or not all(isinstance(v, int) for v in bounds)
                        or not (0 <= bounds[0] < bounds[2] <= width and 0 <= bounds[1] < bounds[3] <= height)):
                    raise ContractError("preview ROI must be an in-bounds integer left/top/right/bottom rectangle")
                left, top, right, bottom = bounds
                cropped = image.crop(bounds)
        finally:
            Image.MAX_IMAGE_PIXELS = max_pixels
        scale = min(1, display_max_side / max(cropped.size))
        size = (max(1, round(cropped.width * scale)), max(1, round(cropped.height * scale)))
        values = np.asarray(cropped.resize(size, Image.Resampling.LANCZOS))
    else:
        if image_array.ndim == 2:
            height, width = image_array.shape
        elif image_array.ndim == 3 and image_array.shape[2] == 3:
            height, width = image_array.shape[:2]
        else:
            raise ContractError("preview expects a 2-D grayscale or RGB TIFF")
        if labels.shape != (height, width):
            raise ContractError("preview image and labels have different pixel geometry")
        bounds = (0, 0, width, height) if roi is None else tuple(roi)
        if (len(bounds) != 4 or not all(isinstance(v, int) for v in bounds)
                or not (0 <= bounds[0] < bounds[2] <= width and 0 <= bounds[1] < bounds[3] <= height)):
            raise ContractError("preview ROI must be an in-bounds integer left/top/right/bottom rectangle")
        left, top, right, bottom = bounds
        scale = min(1, display_max_side / max(right - left, bottom - top))
        size = (max(1, round((right - left) * scale)), max(1, round((bottom - top) * scale)))
        sample_rows = top + np.minimum(np.arange(size[1]) * (bottom - top) // size[1], bottom - top - 1)
        sample_columns = left + np.minimum(np.arange(size[0]) * (right - left) // size[0], right - left - 1)
        values = np.asarray(image_array[sample_rows[:, None], sample_columns[None, :]])
    # Sample sparse labels only for the displayed pixels; no full-resolution
    # dense mask or full-resolution float RGB copies are needed for a preview.
    sample_rows = top + np.minimum(np.arange(size[1]) * (bottom - top) // size[1], bottom - top - 1)
    sample_columns = left + np.minimum(np.arange(size[0]) * (right - left) // size[0], right - left - 1)
    displayed_labels = labels[sample_rows, :][:, sample_columns].toarray()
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
    boundary = find_boundaries(displayed_labels, mode="outer")
    overlay = display.copy()
    overlay[boundary] = [0, 1, 1]
    figure = Figure(figsize=(12, 6), layout="constrained")
    FigureCanvasAgg(figure)
    axes = figure.subplots(1, 2)
    title_suffix = "" if roi is None else f" · ROI {left},{top}:{right},{bottom}"
    for axis, data, title in zip(axes, (display, overlay), ("Input image" + title_suffix, "Native boundaries · no ground truth")):
        axis.imshow(data)
        axis.set_title(title)
        axis.set_axis_off()
    figure.savefig(output, dpi=150)
    return {"status": "rendered", "output": str(output.resolve()),
            "source_pixel_bounds": list(bounds), "display_shape": list(values.shape), "display_only_scaling": True,
            "label_values_modified": False, "claim": "visual diagnostic only, not segmentation accuracy"}
