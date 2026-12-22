#!/usr/bin/env python3
"""Unit tests for T-0975 Coupled Airway Mucus & Nebulizer Shear Pareto Frontier."""
from __future__ import annotations

import json
import sys
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from benchmarks.mucus_pareto import independent_pareto_audit as audit  # noqa: E402
from tools.discovery import delivery_barrier_pareto as pareto  # noqa: E402

ARTIFACT_PATH = ROOT / "benchmarks" / "mucus_pareto" / "pareto_frontier.json"
DONE_PATH = ROOT / "benchmarks" / "mucus_pareto" / "done.md"


class DeliveryBarrierParetoTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls) -> None:
        cls.disk_artifact = json.loads(ARTIFACT_PATH.read_text(encoding="utf-8"))

    def test_positive_controls_pass(self) -> None:
        controls = pareto.verify_positive_controls()
        self.assertTrue(controls["pc1_hard_steric_wall"]["passed"])
        self.assertTrue(controls["pc2_small_neutral_dense_peg"]["passed"])

    def test_reproducible_sha256_matches_disk(self) -> None:
        recomputed = pareto.build_pareto_artifact(DONE_PATH)
        self.assertEqual(recomputed["payload_sha256"], self.disk_artifact["payload_sha256"])
        self.assertEqual(recomputed["summary"], self.disk_artifact["summary"])

    def test_independent_method2_parity_and_pareto(self) -> None:
        report = audit.audit_artifact(self.disk_artifact, tol=1e-9)
        self.assertTrue(report["passed"], report["errors"])
        self.assertEqual(report["total_grid_points"], 924)
        self.assertLessEqual(report["max_relative_error"], 1e-9)

    def test_all_four_planted_defects_caught(self) -> None:
        defects = audit.run_planted_defects(self.disk_artifact)
        self.assertEqual(len(defects), 4)
        for name, caught in defects:
            self.assertTrue(caught, f"Planted defect was not caught: {name}")

    def test_epistemic_labels_and_public_trial_markers(self) -> None:
        ncts = {m["nct_id"]: m for m in self.disk_artifact["public_trial_markers"]}
        self.assertEqual(ncts["NCT05668741"]["overall_status"], "COMPLETED")
        self.assertIsNone(ncts["NCT05668741"]["why_stopped"])
        self.assertEqual(ncts["NCT06515002"]["overall_status"], "TERMINATED")
        self.assertEqual(ncts["NCT06515002"]["why_stopped"], "Sponsor decision")
        for key, param in self.disk_artifact["assumed_unmeasured_parameters"].items():
            self.assertEqual(param["epistemic_label"], "ASSUMED_UNMEASURED", key)


if __name__ == "__main__":
    unittest.main()
