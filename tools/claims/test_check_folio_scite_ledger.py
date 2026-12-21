"""Unit and positive-control tests for Corvol 2015 ledger provenance and folio Scite ledger checks."""
from __future__ import annotations

import json
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

HERE = Path(__file__).resolve().parent
REPO_ROOT = HERE.parents[1]
sys.path.insert(0, str(HERE))

import check_folio_scite_ledger as cfsl  # noqa: E402

CORVOL_DOI = "10.1038/ncomms9382"
LEDGER_PATH = REPO_ROOT / "sources" / "cite-check-ledger.jsonl"


class FolioSciteLedgerTests(unittest.TestCase):
    def test_corvol_2015_present_in_committed_ledger_with_contrasting_note(self) -> None:
        verified = cfsl.load_verified_scite_dois(LEDGER_PATH)
        self.assertIn(CORVOL_DOI, verified, "Corvol 2015 DOI 10.1038/ncomms9382 missing from cite-check-ledger.jsonl")
        row = verified[CORVOL_DOI]
        self.assertEqual(row.get("verdict"), "PASS")
        self.assertTrue(row.get("scite_verified"))
        self.assertEqual(row.get("publisher_date"), "2015")
        self.assertEqual(row.get("editorial_notices"), 0)
        self.assertIn("five modifier loci", str(row.get("title") or "").lower())
        tally = row.get("scite_tally") or {}
        for k in ("citingPublications", "supporting", "contrasting", "mentioning"):
            self.assertIsInstance(tally.get(k), int)
            self.assertGreaterEqual(tally[k], 0)
        self.assertGreaterEqual(tally["contrasting"], 1)

        note = row.get("contrasting_citation")
        self.assertIsInstance(note, dict, "Row must carry contrasting_citation provenance beside it")
        self.assertTrue(str(note.get("contrasting_doi") or "").strip())
        self.assertTrue(str(note.get("contested_claim") or "").strip())
        self.assertTrue(str(note.get("search_run") or "").strip())

    def test_l09_style_folio_passes_against_committed_ledger(self) -> None:
        with tempfile.TemporaryDirectory() as td:
            l09 = Path(td) / "l09.py"
            l09.write_text(
                "FOLIO = {\n"
                "  'folio_id': 'L.09',\n"
                "  'doi': '10.1038/ncomms9382',\n"
                "  'scite': {'doi': '10.1038/ncomms9382', 'citing_publications': 331, 'supporting': 16, 'mentioning': 370, 'contrasting': 1},\n"
                "}\n",
                encoding="utf-8",
            )
            failures = cfsl.check_folio_files([l09], ledger_path=LEDGER_PATH)
            self.assertEqual(failures, [], f"Unexpected failures for ledger-backed L.09 folio: {failures}")

    def test_planted_defect_missing_ledger_doi_fails_closed(self) -> None:
        failures = cfsl.run_planted_defect_check(ledger_path=LEDGER_PATH)
        self.assertEqual(len(failures), 1)
        self.assertIn("FOLIO-SCITE-LEDGER-MISSING", failures[0])
        self.assertIn("10.9999/unregistered.defect.2026", failures[0])

    def test_camel_case_tally_keys_are_also_checked(self) -> None:
        with tempfile.TemporaryDirectory() as td:
            camel = Path(td) / "camel_folio.py"
            camel.write_text(
                "FOLIO = {'doi': '10.9999/camel.defect', 'scite': {'doi': '10.9999/camel.defect', 'citingPublications': 7}}\n",
                encoding="utf-8",
            )
            failures = cfsl.check_folio_files([camel], ledger_path=LEDGER_PATH)
            self.assertEqual(len(failures), 1)
            self.assertIn("10.9999/camel.defect", failures[0])

    def test_cli_planted_defect_exits_nonzero(self) -> None:
        proc = subprocess.run(
            [sys.executable, str(HERE / "check_folio_scite_ledger.py"), "--planted-defect"],
            cwd=str(REPO_ROOT),
            capture_output=True,
            text=True,
            encoding="utf-8",
        )
        self.assertEqual(proc.returncode, 1, f"Expected exit 1 on --planted-defect, got {proc.returncode}: {proc.stdout}")
        self.assertIn("FOLIO-SCITE-LEDGER-MISSING", proc.stdout)


if __name__ == "__main__":
    unittest.main()
