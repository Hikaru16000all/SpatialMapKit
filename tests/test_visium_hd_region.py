import json
import tempfile
import unittest
from pathlib import Path

import anndata as ad
import h5py
import numpy as np
import pandas as pd
from scipy import sparse

from spatialmapkit.visium_hd_region import execute_region, load_region_config
from spatialmapkit.visium_hd_region_audit import audit_region
from spatialmapkit.errors import ContractError


class VisiumRegionTest(unittest.TestCase):
    def test_id_join_preserves_counts_and_explicit_region(self):
        with tempfile.TemporaryDirectory() as folder:
            root = Path(folder)
            source = root / "source"
            source.mkdir()
            counts = sparse.csc_matrix(np.array([[1, 2, 3], [4, 5, 6]], dtype=np.int32))
            with h5py.File(source / "filtered_feature_bc_matrix.h5", "w") as f:
                m = f.create_group("matrix")
                for name, value in (("data", counts.data), ("indices", counts.indices),
                                    ("indptr", counts.indptr), ("shape", counts.shape),
                                    ("barcodes", np.array([b"b", b"a", b"c"]))):
                    m.create_dataset(name, data=value)
                features = m.create_group("features")
                for name, value in (("id", [b"g1", b"g2"]), ("name", [b"G1", b"G2"]),
                                    ("feature_type", [b"Gene Expression", b"Gene Expression"])):
                    features.create_dataset(name, data=value)
            pd.DataFrame({"barcode": ["a", "missing", "b", "c"], "array_row": [1, 2, 3, 4],
                          "array_col": [1, 2, 3, 4], "in_tissue": [1] * 4,
                          "pxl_row_in_fullres": [11., 12., 13., 50.],
                          "pxl_col_in_fullres": [21., 22., 23., 50.]}).to_parquet(source / "tissue_positions.parquet")
            (source / "scalefactors_json.json").write_text(json.dumps({"bin_size_um": 2, "microns_per_pixel": 0.25}))
            config = {"schema_version": 1, "source": "source", "output": "region", "dataset_id": "test",
                      "bbox_xyxy": [20, 10, 30, 20], "budget": {"memory_gib": 4}}
            (root / "config.json").write_text(json.dumps(config))
            result = execute_region(load_region_config(root / "config.json"))
            data = ad.read_h5ad(root / "region/spatial.h5ad")
            self.assertEqual(list(data.obs_names), ["b", "a"])
            np.testing.assert_array_equal(data.X.toarray(), [[1, 4], [2, 5]])
            np.testing.assert_array_equal(data.obsm["region_pixels"], [[3, 3], [1, 1]])
            self.assertEqual(result["region_positions_without_filtered_counts"], 1)
            self.assertFalse(result["image_to_bin_registration_verified"])
            audit = audit_region(source, root / "region/spatial.h5ad", root / "audit.json")
            self.assertTrue(audit["all_imported_counts_exact"])
            data.X.data[0] += 1
            data.write_h5ad(root / "altered.h5ad")
            with self.assertRaises(ContractError):
                audit_region(source, root / "altered.h5ad", root / "failed_audit.json")


if __name__ == "__main__":
    unittest.main()
