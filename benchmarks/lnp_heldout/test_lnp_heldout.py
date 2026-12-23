#!/usr/bin/env python3
"""Unit and planted-defect tests for benchmarks/lnp_heldout/ (CI-safe with and without manual CSV)."""
from __future__ import annotations

import json
import sys
import unittest
from pathlib import Path

BENCH_DIR = Path(__file__).resolve().parent
REPO_ROOT = BENCH_DIR.parent.parent
for p in (str(REPO_ROOT), str(BENCH_DIR)):
    if p not in sys.path:
        sys.path.insert(0, p)

import lnp_heldout_audit as mod
from tools.discovery.ali_airway_lnp_transfection_kinetics import DOSE_LABEL


def make_synthetic_inhaled_dataset(n_studies: int = 4, n_per_study: int = 10) -> list[dict]:
    """Build a clean synthetic nebulized LNP dataset where airway retention drives lung expression."""
    rows = []
    for s in range(n_studies):
        for i in range(n_per_study):
            diam = 45.0 + 7.5 * i + 0.5 * s
            zeta = -2.0 + 2.2 * i
            # Deliberately uninformative pKa so airway model beats pKa baseline cleanly
            pka = 6.0 + 0.15 * ((i + 3 * s) % 7)
            true_ret = mod.score_airway_lnp_model(diam, zeta)
            rows.append({
                "study_id": f"10.9999/synth.airway.{s + 1}",
                "route": "nebulized",
                "diameter_nm": diam,
                "zeta_mv": zeta,
                "pka": pka,
                "lung_expression": 1e5 * (true_ret + 0.01 * (s + 1)),
                "expression_unit": "photons/s",
            })
    return rows


class TestLnpHeldoutBenchmark(unittest.TestCase):
    def test_synthetic_end_to_end_supported_positive_control(self) -> None:
        rows = make_synthetic_inhaled_dataset(n_studies=4, n_per_study=10)
        res = mod.evaluate_harmonized_studies(rows, seed=20261223, n_resamples=1000)
        self.assertEqual(res["outcome"], "supported")
        self.assertEqual(res["qualifying_studies"], 4)
        self.assertGreater(res["interval_low"], 0.0)
        self.assertEqual(res["dose_label"], DOSE_LABEL)

    def test_planted_defect_1_iv_route_contamination_rejected(self) -> None:
        """Planted Defect 1: IV lung-tropic rows must NOT enter the inhaled airway cohort."""
        rows = make_synthetic_inhaled_dataset(n_studies=3, n_per_study=8)
        for r in rows:
            r["route"] = "intravenous"
        res = mod.evaluate_harmonized_studies(rows, seed=20261223, n_resamples=200)
        self.assertEqual(res["outcome"], "could_not_test")
        self.assertEqual(res["qualifying_studies"], 0)

    def test_planted_defect_2_missing_zeta_or_pka_fails_closed(self) -> None:
        """Planted Defect 2: Missing zeta or pKa must fail closed to could_not_test."""
        rows = make_synthetic_inhaled_dataset(n_studies=3, n_per_study=8)
        for r in rows:
            if r["study_id"].endswith(".3"):
                r["zeta_mv"] = None
        res = mod.evaluate_harmonized_studies(rows, seed=20261223, n_resamples=200)
        self.assertEqual(res["outcome"], "could_not_test")
        self.assertEqual(res["qualifying_studies"], 2)

        rows2 = make_synthetic_inhaled_dataset(n_studies=3, n_per_study=8)
        for r in rows2:
            r["pka"] = None
        res2 = mod.evaluate_harmonized_studies(rows2, seed=20261223, n_resamples=200)
        self.assertEqual(res2["outcome"], "could_not_test")
        self.assertEqual(res2["qualifying_studies"], 0)

    def test_planted_defect_2b_mixed_units_within_study_rejected(self) -> None:
        """Mixed expression units inside a single study must disqualify that study."""
        rows = make_synthetic_inhaled_dataset(n_studies=3, n_per_study=8)
        rows[0]["expression_unit"] = "fold"
        res = mod.evaluate_harmonized_studies(rows, seed=20261223, n_resamples=200)
        self.assertEqual(res["outcome"], "could_not_test")
        self.assertEqual(res["qualifying_studies"], 2)

    def test_planted_defect_3_free_text_leak_guard_catches_leak(self) -> None:
        """Planted Defect 3: Verbatim bioactivity_profile text in output must raise AssertionError."""
        secret_bio = "In vivo nebulized luciferase readout in BALB/c mice showed strong lung luminescence."
        rows = [{"bioactivity_profile": secret_bio, "synthesis_info": "", "nucleic_acid_sequence": ""}]
        with self.assertRaises(AssertionError):
            mod.assert_no_free_text_leak({"leaked": secret_bio}, rows)
        # Clean aggregate output passes
        mod.assert_no_free_text_leak({"outcome": "could_not_test", "counts": 10}, rows)

    def test_planted_defect_4_study_identity_shuffle_collapses_to_chance(self) -> None:
        """Planted Defect 4: Study-identity 1-NN works on clustered studies and collapses when shuffled."""
        synth_rows = []
        for s in range(10):
            for i in range(10):
                synth_rows.append({
                    "paper_doi": f"10.9999/study.{s}",
                    "particle_size_nm_std": str(50.0 + 25.0 * s + 0.4 * i),
                    "pdi_std": str(0.05 + 0.03 * s),
                    "zeta_potential_mv_std": str(-20.0 + 4.0 * s + 0.1 * i),
                    "encapsulation_efficiency_percent_std": str(60.0 + 3.5 * s),
                    "loading_capacity_std": str(1.0 + 0.5 * s),
                    "lipid_molar_ratio": f"{35 + s}:10:{45 - s}:1.5",
                })
        real_fp = mod.study_identity_fingerprinting(synth_rows, shuffle_labels=False)
        shuf_fp = mod.study_identity_fingerprinting(synth_rows, shuffle_labels=True)
        self.assertGreater(real_fp["accuracy"], 0.90)
        self.assertLessEqual(shuf_fp["accuracy"], 0.25)

    def test_committed_results_and_optional_local_csv_audit(self) -> None:
        res_path = BENCH_DIR / "results" / "results.json"
        md_path = BENCH_DIR / "results" / "RESULTS.md"
        committed = None
        if res_path.is_file():
            committed = json.loads(res_path.read_text(encoding="utf-8"))
            self.assertEqual(committed["outcome"], "could_not_test")
            self.assertEqual(committed["source_sha256"], mod.EXPECTED_SHA256)
            self.assertEqual(committed["dose_label"], DOSE_LABEL)
            self.assertTrue(committed["study_identity_diagnostic"]["negative_control_passed"])
        csv_path = REPO_ROOT / mod.EXPECTED_CSV_REL
        if csv_path.is_file():
            live = mod.audit_lnp_atlas_csv(csv_path, verify_hashes=True)
            self.assertEqual(live["outcome"], "could_not_test")
            self.assertEqual(live["dataset_totals"]["inhaled_airway_dois"], 3)
            self.assertEqual(live["pre_registered_gates"]["inhaled_studies_fully_qualifying"], 0)
            self.assertTrue(live["study_identity_diagnostic"]["negative_control_passed"])
            if committed is not None:
                self.assertEqual(live, committed)
            if md_path.is_file():
                self.assertEqual(mod.render_markdown_report(live), md_path.read_text(encoding="utf-8"))


if __name__ == "__main__":
    unittest.main()
