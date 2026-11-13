"""Diagnostic figures never alter numerical segmentation/mapping outputs."""
from pathlib import Path

import numpy as np
from PIL import Image
from scipy import sparse

from .errors import ContractError

MAX_COMPRESSED_PREVIEW_DECODE_BYTES = 512 * 1024**2


def _compressed_stripped_tiff_roi(image_path, labels_shape, roi, display_max_side):
    """Decode only sampled strips for a grayscale, strip-compressed TIFF ROI."""
    try:
        import tifffile
    except ImportError:
        return None
    with tifffile.TiffFile(image_path) as tif:
        if len(tif.pages) != 1:
            return None
        page = tif.pages[0]
        if page.is_tiled or page.samplesperpixel != 1 or len(page.shape) != 2:
            return None
        height, width = page.shape
        if labels_shape != (height, width):
            raise ContractError("preview image and labels have different pixel geometry")
        bounds = (0, 0, width, height) if roi is None else tuple(roi)
        if (len(bounds) != 4 or not all(isinstance(value, int) for value in bounds)
                or not (0 <= bounds[0] < bounds[2] <= width
                        and 0 <= bounds[1] < bounds[3] <= height)):
            raise ContractError("preview ROI must be an in-bounds integer left/top/right/bottom rectangle")
        left, top, right, bottom = bounds
        scale = min(1, display_max_side / max(right - left, bottom - top))
        size = (max(1, round((right - left) * scale)),
                max(1, round((bottom - top) * scale)))
        sample_rows = top + np.minimum(
            np.arange(size[1]) * (bottom - top) // size[1], bottom - top - 1)
        sample_columns = left + np.minimum(
            np.arange(size[0]) * (right - left) // size[0], right - left - 1)
        rows_per_strip = int(page.rowsperstrip)
        if rows_per_strip < 1:
            return None
        strip_ids = sample_rows // rows_per_strip
        decode_bytes = sum(
            min(rows_per_strip, height - int(strip_id) * rows_per_strip)
            * width * np.dtype(page.dtype).itemsize
            for strip_id in np.unique(strip_ids))
        if decode_bytes > MAX_COMPRESSED_PREVIEW_DECODE_BYTES:
            raise ContractError("compressed TIFF ROI exceeds the 512 MiB decode budget")
        values = np.empty((size[1], size[0]), dtype=page.dtype)
        for strip_id in np.unique(strip_ids):
            strip_id = int(strip_id)
            tif.filehandle.seek(int(page.dataoffsets[strip_id]))
            encoded = tif.filehandle.read(int(page.databytecounts[strip_id]))
            decoded, _, _ = page.decode(encoded, strip_id)
            strip_rows = decoded[0, :, :, 0]
            output_rows = np.flatnonzero(strip_ids == strip_id)
            local_rows = sample_rows[output_rows] - strip_id * rows_per_strip
            values[output_rows] = strip_rows[local_rows[:, None], sample_columns]
        return bounds, size, values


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
            bounded = _compressed_stripped_tiff_roi(image_path, labels.shape, roi, display_max_side)
            if bounded is not None:
                bounds, size, values = bounded
                left, top, right, bottom = bounds
            else:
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
                    if (len(bounds) != 4 or not all(isinstance(value, int) for value in bounds)
                            or not (0 <= bounds[0] < bounds[2] <= width
                                    and 0 <= bounds[1] < bounds[3] <= height)):
                        raise ContractError("preview ROI must be an in-bounds integer left/top/right/bottom rectangle")
                    left, top, right, bottom = bounds
                    cropped = image.crop(bounds)
                scale = min(1, display_max_side / max(cropped.size))
                size = (max(1, round(cropped.width * scale)), max(1, round(cropped.height * scale)))
                values = np.asarray(cropped.resize(size, Image.Resampling.LANCZOS))
        finally:
            Image.MAX_IMAGE_PIXELS = max_pixels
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
    boundary = np.zeros(displayed_labels.shape, dtype=bool)
    horizontal = displayed_labels[:, 1:] != displayed_labels[:, :-1]
    vertical = displayed_labels[1:, :] != displayed_labels[:-1, :]
    boundary[:, 1:] |= horizontal
    boundary[:, :-1] |= horizontal
    boundary[1:, :] |= vertical
    boundary[:-1, :] |= vertical
    input_rgb = np.clip(display * 255, 0, 255).astype(np.uint8)
    overlay = input_rgb.copy()
    overlay[boundary] = [0, 255, 255]
    title_suffix = "" if roi is None else f" · ROI {left},{top}:{right},{bottom}"
    title_height = 32
    canvas = Image.new("RGB", (size[0] * 2, size[1] + title_height), "white")
    canvas.paste(Image.fromarray(input_rgb, mode="RGB"), (0, title_height))
    canvas.paste(Image.fromarray(overlay, mode="RGB"), (size[0], title_height))
    from PIL import ImageDraw
    draw = ImageDraw.Draw(canvas)
    draw.text((8, 8), "Input image" + title_suffix, fill="black")
    draw.text((size[0] + 8, 8), "Native boundaries · no ground truth", fill="black")
    canvas.save(output)
    return {"status": "rendered", "output": str(output.resolve()),
            "source_pixel_bounds": list(bounds), "display_shape": list(values.shape), "display_only_scaling": True,
            "label_values_modified": False, "claim": "visual diagnostic only, not segmentation accuracy"}
