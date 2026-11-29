"""Offline tests for PRED-0019: positive controls, frozen-fixture re-evaluation and the independent audit."""
from __future__ import annotations

import subprocess
import sys
import unittest
from fractions import Fraction
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

import results_posting_by_sponsor as bm  # noqa: E402


class Controls(unittest.TestCase):
    def test_controls_pass(self):
        self.assertEqual(len(bm.run_controls()), 3)

    def test_fisher_exact_small_table(self):
        self.assertEqual(bm.fisher_one_sided(3, 3, 0, 3), Fraction(1, 20))

    def test_newcombe_worked_example(self):
        lo, hi = bm.newcombe(56, 70, 48, 80)
        self.assertAlmostEqual(lo, 0.0524, places=4)
        self.assertAlmostEqual(hi, 0.3339, places=4)

    def test_planted_phase12_excluded(self):
        rec = {"studyType": "INTERVENTIONAL", "conditions": ["Cystic Fibrosis"], "phases": ["PHASE1", "PHASE2"],
               "overallStatus": "COMPLETED", "primaryCompletionDate": "2020-01-01", "countries": ["United States"],
               "isFdaRegulatedDrug": True}
        self.assertEqual(bm.exclusion_reason(rec), "r3_phase")


class Frozen(unittest.TestCase):
    def _run(self, *args):
        return subprocess.run([sys.executable, *args], cwd=HERE, capture_output=True, text=True)

    def test_check_matches_saved_results(self):
        r = self._run("results_posting_by_sponsor.py", "--check")
        self.assertEqual(r.returncode, 0, r.stdout + r.stderr)
        self.assertIn("'outcome': 'refuted'", r.stdout)

    def test_independent_audit(self):
        r = self._run("independent_audit.py", "--check")
        self.assertEqual(r.returncode, 0, r.stdout + r.stderr)

    def test_fetch_refuses_second_run(self):
        r = self._run("results_posting_by_sponsor.py", "--fetch")
        self.assertEqual(r.returncode, 1)
        self.assertIn("one fetch", r.stdout)


if __name__ == "__main__":
    unittest.main()
