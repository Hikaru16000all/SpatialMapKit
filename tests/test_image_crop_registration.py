import json
import tempfile
import unittest
from pathlib import Path

import numpy as np
from PIL import Image
import tifffile

from spatialmapkit.errors import ContractError
from spatialmapkit.image_crop_registration import execute_registration, load_registration_config


class CropRegistrationTest(unittest.TestCase):
    def test_exact_crop_and_invalid_input(self):
        with tempfile.TemporaryDirectory() as folder:
            root = Path(folder)
            source = np.random.default_rng(9).integers(0, 256, (192, 224, 3), dtype=np.uint8)
            tifffile.imwrite(root / "source.tif", source, photometric="rgb")
            Image.fromarray(source[60:124, 82:146]).save(root / "template.png")
            config = {"schema_version": 1, "source_image": "source.tif", "template_image": "template.png",
                      "output": "result", "downsample": 2, "memory_mib": 2048}
            (root / "config.json").write_text(json.dumps(config))
            report = execute_registration(load_registration_config(root / "config.json"))
            self.assertEqual(report["bbox_xyxy_zero_based_half_open"], [82, 60, 146, 124])
            self.assertEqual(report["exact_pixel_fraction"], 1.0)
            self.assertFalse(report["registration_verified"])
            config["downsample"] = 0
            (root / "config.json").write_text(json.dumps(config))
            with self.assertRaises(ContractError):
                load_registration_config(root / "config.json")


if __name__ == "__main__":
    unittest.main()
