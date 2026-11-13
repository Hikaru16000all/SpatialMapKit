import numpy as np
from PIL import Image
from scipy import sparse
import tifffile

import spatialmapkit.previews as previews


def test_compressed_strip_tiff_roi_uses_bounded_decode_budget(tmp_path, monkeypatch):
    image_path = tmp_path / "registered-dapi.tif"
    labels_path = tmp_path / "labels.npz"
    output_path = tmp_path / "preview.png"
    source = np.arange(64 * 80, dtype=np.uint16).reshape(64, 80)
    tifffile.imwrite(image_path, source, compression="deflate", rowsperstrip=1)
    labels = np.zeros(source.shape, dtype=np.uint32)
    labels[15:50, 20:60] = 1
    labels[25:40, 35:50] = 2
    sparse.save_npz(labels_path, sparse.csr_matrix(labels))
    monkeypatch.setattr(previews, "MAX_COMPRESSED_PREVIEW_DECODE_BYTES", 4096)

    report = previews.segmentation_preview(
        image_path, labels_path, output_path, roi=(2, 3, 78, 61), display_max_side=16)

    assert report["status"] == "rendered"
    assert report["source_pixel_bounds"] == [2, 3, 78, 61]
    assert report["display_shape"] == [12, 16]
    with Image.open(output_path) as preview:
        assert preview.size == (32, 44)
        rendered = np.asarray(preview)
    assert np.any((rendered[:, :, 0] == 0) & (rendered[:, :, 1] == 255)
                  & (rendered[:, :, 2] == 255))
