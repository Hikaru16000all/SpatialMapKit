import tempfile
import unittest
import json
from pathlib import Path

import numpy as np

from examples.method_plugin.polyomino_external import (
    _tree_cpu_seconds,
    _tree_rss_bytes,
    estimate_working_bytes,
    effective_memory_limit_bytes,
    export_score_graph,
    load_capacities,
    read_capacity_source,
    validate_paired_rna_axes,
)
from spatialmapkit.score_io import read_score_graph
import psutil


class PolyominoExternalTests(unittest.TestCase):
    def test_frozen_config_includes_supervisor_cache_root(self):
        path = Path(__file__).resolve().parents[1] / "examples/benchmark/dbitplus_spot_rna_holdout_polyomino_source_v1.json"
        config = json.loads(path.read_text(encoding="utf-8"))
        self.assertTrue(config["cache_root"].endswith("/runtime/polyomino-cache"))
        self.assertEqual(config["producer_commit"], "d0f6d29")
        self.assertEqual(config["producer_budget"], {
            "memory_gib": 384, "disk_gib": 48, "threads": 16,
            "timeout_seconds": 172800, "max_output_gib": 32})
        self.assertEqual(config["mapping_budget"], {
            "memory_gib": 64, "disk_gib": 24, "threads": 4,
            "timeout_seconds": 172800, "max_output_gib": 24})

    def test_estimate_scales_with_complete_reference_by_spot_matrix(self):
        small = estimate_working_bytes(2, 3, 4)
        large = estimate_working_bytes(4, 6, 4)
        self.assertGreater(large, small)

    def test_effective_memory_cap_preserves_quarter_available_memory(self):
        gib = 1024**3
        self.assertEqual(effective_memory_limit_bytes(384, 400 * gib), 300 * gib)
        self.assertEqual(effective_memory_limit_bytes(128, 400 * gib), 128 * gib)
        with self.assertRaises(ValueError):
            effective_memory_limit_bytes(256, 0)

    def test_paired_rna_may_contain_additional_features_but_must_cover_mapping_axis(self):
        paired_count = validate_paired_rna_axes(
            ["r1", "r2"], ["g1", "g2"], ["r1", "r2"], ["heldout", "g2", "g1"])
        self.assertEqual(paired_count, 3)
        with self.assertRaisesRegex(ValueError, "lacks 1 frozen mapping feature IDs"):
            validate_paired_rna_axes(
                ["r1", "r2"], ["g1", "g2"], ["r1", "r2"], ["heldout", "g1"])
        with self.assertRaisesRegex(ValueError, "complete reference axis"):
            validate_paired_rna_axes(
                ["r1", "r2"], ["g1", "g2"], ["r2", "r1"], ["g1", "g2"])

    def test_supervisor_resource_sampling_reports_current_process(self):
        current = psutil.Process()
        self.assertGreater(_tree_rss_bytes(current), 0)
        self.assertGreaterEqual(_tree_cpu_seconds(current), 0.0)

    def test_capacity_axis_is_exact_and_reordered_to_spots(self):
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "capacity.csv"
            path.write_text("spot_id,capacity,capacity_source\ns2,3,registered\ns1,1,registered\n", encoding="utf-8")
            actual = load_capacities(path, ["s1", "s2"], "spot_id", "capacity")
            np.testing.assert_array_equal(actual, [1, 3])
            self.assertEqual(read_capacity_source(path), "registered")

    def test_export_transposed_native_probability_graph_and_complete_support(self):
        with tempfile.TemporaryDirectory() as directory:
            graph = Path(directory) / "graph"
            # Adapter contract is spot x reference; input below is already
            # transposed from upstream reference x spot output.
            matrix = np.asarray([[0.8, 0.2], [0.1, 0.9]], dtype=np.float32)
            export_score_graph(graph, matrix, ["s1", "s2"], ["c1", "c2"], ["g1"],
                "source", {}, {"native": "Polyomino"})
            rows, cols, scores, manifest = read_score_graph(graph,
                ["s1", "s2"], ["c1", "c2"], expected_feature_ids=["g1"])
            self.assertEqual(len(rows), 4)
            self.assertEqual(manifest["method_id"], "Polyomino")
            self.assertEqual(manifest["score_semantics"], "probability")
            np.testing.assert_allclose(scores, [0.8, 0.2, 0.1, 0.9])

    def test_export_rejects_missing_reference_support(self):
        with tempfile.TemporaryDirectory() as directory:
            with self.assertRaises(ValueError):
                export_score_graph(Path(directory) / "graph", np.asarray([[1.0, 0.0]]),
                    ["s1"], ["c1", "c2"], ["g1"], "source", {}, {})


if __name__ == "__main__":
    unittest.main()
