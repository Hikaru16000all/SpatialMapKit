import sys
from pathlib import Path
import tempfile
import unittest
import json

import anndata as ad
import numpy as np
import pandas as pd
from unittest.mock import patch

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from examples.method_plugin.celink_external import (
    estimate_working_bytes,
    export_score_graph,
    inspect_inputs,
    record_launch_failure,
    restore_transport_axes,
    runtime_cache_root,
    select_cpu_affinity,
    validate_transport,
)
from spatialmapkit.matching import assign_spots
from spatialmapkit.errors import ResourceLimit
from spatialmapkit.resources import Budget
from spatialmapkit.score_io import read_score_graph


class CelLinkExternalTests(unittest.TestCase):
    def test_runtime_cache_root_follows_active_interpreter(self):
        with tempfile.TemporaryDirectory() as directory:
            prefix = Path(directory) / "miniforge" / "envs" / "celink-py312"
            executable = prefix / "bin" / "python"
            executable.parent.mkdir(parents=True)
            executable.touch()
            self.assertEqual(runtime_cache_root(executable), prefix.resolve())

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

    def test_cpu_budget_fails_closed_when_affinity_is_unavailable(self):
        self.assertEqual(select_cpu_affinity([2, 4, 6], 2), [2, 4])
        with self.assertRaises(ResourceLimit):
            select_cpu_affinity([], 1)
        with self.assertRaises(ResourceLimit):
            select_cpu_affinity([2], 2)

    def test_supervisor_records_cpu_launch_failure(self):
        with tempfile.TemporaryDirectory() as directory:
            parent = Path(directory)
            output = parent / "producer"
            status = parent / "producer.supervisor.json"
            log = parent / "producer.worker.log"
            record_launch_failure(output, status, log, {"truth_input_used": False},
                "CPU affinity unavailable")
            record = json.loads(status.read_text(encoding="utf-8"))
            failure = json.loads((parent / "producer.failure.json").read_text(encoding="utf-8"))
            self.assertEqual(record["termination_reason"], "CPU affinity unavailable")
            self.assertEqual(record["cpu_affinity_status"], "not_enforced")
            self.assertEqual(failure["status"], "failed")

    def test_producer_preflight_checks_axes_and_preserves_memory_reserve(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            output_parent = root / "case"
            output_parent.mkdir()
            spatial = ad.AnnData(np.ones((2, 2)),
                obs=pd.DataFrame(index=["s1", "s2"]),
                var=pd.DataFrame(index=["g1", "g2"]))
            spatial.obsm["spatial"] = np.asarray([[0.0, 0.0], [1.0, 1.0]])
            reference = ad.AnnData(np.ones((3, 2)),
                obs=pd.DataFrame(index=["r1", "r2", "r3"]),
                var=pd.DataFrame(index=["g1", "g2"]))
            spatial_path, reference_path = root / "spatial.h5ad", root / "reference.h5ad"
            spatial.write_h5ad(spatial_path)
            reference.write_h5ad(reference_path)
            output = output_parent / "producer"
            budget = Budget(memory_gib=8, disk_gib=1, threads=1,
                timeout_seconds=60, max_output_gib=1)
            with patch("examples.method_plugin.celink_external.preflight",
                       return_value={"available_memory_bytes": 8 * 1024**3,
                                     "free_disk_bytes": 8 * 1024**3}):
                result = inspect_inputs(spatial_path, reference_path, output, budget)
            with patch("examples.method_plugin.celink_external.preflight",
                       return_value={"available_memory_bytes": 3 * 1024**3,
                                     "free_disk_bytes": 8 * 1024**3}):
                with self.assertRaises(ResourceLimit):
                    inspect_inputs(spatial_path, reference_path, output, budget)
            self.assertEqual(result["target_count"], 2)
            self.assertEqual(result["reference_count"], 3)
            self.assertEqual(result["feature_count"], 2)
            self.assertTrue(result["estimate_not_measured"])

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
