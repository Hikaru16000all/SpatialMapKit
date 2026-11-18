import sys
from pathlib import Path
import tempfile
import unittest

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from examples.method_plugin.celink_external import (
    estimate_working_bytes,
    export_score_graph,
    restore_transport_axes,
    validate_transport,
)
from spatialmapkit.matching import assign_spots
from spatialmapkit.score_io import read_score_graph


class CelLinkExternalTests(unittest.TestCase):
    def test_partition_axes_restore_native_transport(self):
        native = np.asarray([[0.1, 0.2, 0.3], [0.4, 0.5, 0.6]])
        restored = restore_transport_axes(native, [1, 0], [2, 0, 1], 2, 3)
        np.testing.assert_array_equal(restored, [[0.5, 0.6, 0.4], [0.2, 0.3, 0.1]])

    def test_transport_requires_positive_support_for_every_spatial_row(self):
        values = np.asarray([[0.0, 0.5], [0.2, 0.3]])
        report = validate_transport(values)
        self.assertEqual(report["target_row_mass_zero_count"], 0)
        for bad in (np.asarray([[0.0, 0.0]]), np.asarray([[np.nan, 1.0]]),
                    np.asarray([[-0.1, 1.0]])):
            with self.subTest(bad=bad.tolist()):
                with self.assertRaises(ValueError):
                    validate_transport(bad)

    def test_complete_support_preflight_includes_native_and_graph_arrays(self):
        class Axis:
            n_obs = 2
            n_vars = 3

        target, reference = Axis(), Axis()
        reference.n_obs = 4
        reference.n_vars = 5
        method = 8 * (4 * 5 + 2 * 3 + 3 * 2 * 4 + 2 * 5 + 2 * 3 + 4 * 3)
        expected = method + 24 * 2 * 4 + 2 * 1024**3
        self.assertEqual(estimate_working_bytes(target, reference, 3), expected)

    def test_native_transport_graph_runs_through_exact_capacity_decoder(self):
        transport = np.asarray([[0.1, 0.8, 0.1], [0.9, 0.1, 0.1]])
        with tempfile.TemporaryDirectory() as directory:
            graph_dir = Path(directory) / "score_graph"
            edge_count = export_score_graph(graph_dir, transport,
                ["spot-a", "spot-b"], ["ref-a", "ref-b", "ref-c"],
                ["g1", "g2"], {"python": "3.12"}, {"metric": "corr"})
            self.assertEqual(edge_count, 6)
            rows, columns, values, manifest = read_score_graph(
                graph_dir, ["spot-a", "spot-b"], ["ref-a", "ref-b", "ref-c"],
                expected_feature_ids=["g1", "g2"])
            scores = np.zeros((2, 3), dtype=np.float64)
            support = np.zeros((2, 3), dtype=bool)
            scores[rows, columns] = values
            support[rows, columns] = True
            result = assign_spots(scores, support, ["spot-a", "spot-b"],
                ["ref-a", "ref-b", "ref-c"], np.asarray([1, 1], dtype=np.int64),
                capacity_source="same_section_registered_mxif_cell_count")
            self.assertEqual(result.spatial_ids, ("spot-a", "spot-b"))
            self.assertEqual(result.reference_ids, ("ref-b", "ref-a"))
            self.assertEqual(len(set(result.reference_ids)), 2)
            self.assertIn("all positive native transport edges", manifest["adaptation"])
            self.assertEqual(result.provenance["capacity_source"],
                "same_section_registered_mxif_cell_count")


if __name__ == "__main__":
    unittest.main()
