"""Unit and positive-control tests for Stage 0 PDB 9DW9 admission and mucus-diffusion Pareto grounding."""
from __future__ import annotations

import hashlib
import json
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest

HERE = Path(__file__).resolve().parent
REPO_ROOT = HERE.parents[1]
sys.path.insert(0, str(HERE))

import audit_pareto_frontier as apf  # noqa: E402
import build_pareto_frontier as bpf  # noqa: E402


class ParetoGroundingTests(unittest.TestCase):
    def test_pdb_9dw9_admitted_in_catalog_with_chain_a_note(self) -> None:
        cat = (REPO_ROOT / "sources" / "catalog.yaml").read_text(encoding="utf-8")
        self.assertIn("id: rcsb-pdb-9dw9", cat)
        self.assertIn("https://files.rcsb.org/download/9DW9.cif.gz", cat)
        self.assertIn("29200610764a888e88ee423051f0dcf8597211607d3ebb727e21b3dbe7d61627", cat)
        self.assertIn("Chain A", cat)
        self.assertIn("Bos taurus PKA-C", cat)

    def test_builder_is_byte_for_byte_reproducible(self) -> None:
        committed_json = (HERE / "mucus_diffusion_pareto.json").read_bytes()
        committed_sha = (HERE / "mucus_diffusion_pareto.sha256").read_text(encoding="utf-8").strip().split()[0]
        self.assertEqual(hashlib.sha256(committed_json).hexdigest(), committed_sha)

        with tempfile.TemporaryDirectory() as td:
            out_json = Path(td) / "mucus_diffusion_pareto.json"
            out_sha = Path(td) / "mucus_diffusion_pareto.sha256"
            _, digest = bpf.write_artifacts(json_out=out_json, sha_out=out_sha)
            self.assertEqual(digest, committed_sha)
            self.assertEqual(out_json.read_bytes(), committed_json)

    def test_independent_auditor_passes_and_catches_planted_defect(self) -> None:
        failures, summary = apf.audit_artifact(planted_defect=False)
        self.assertEqual(failures, [], f"Unexpected audit failures: {failures}")
        self.assertEqual(summary["status"], "PASS")
        self.assertEqual(summary["recomputed_total_points"], 2268)
        self.assertEqual(summary["recomputed_pareto_points"], 156)

        proc = subprocess.run(
            [sys.executable, str(HERE / "audit_pareto_frontier.py"), "--planted-defect"],
            cwd=str(REPO_ROOT),
            capture_output=True,
            text=True,
            encoding="utf-8",
        )
        self.assertEqual(proc.returncode, 1, f"Planted defect was not caught: {proc.stdout}")
        out = json.loads(proc.stdout)
        self.assertEqual(out["status"], "FAIL")
        self.assertGreaterEqual(out["failure_count"], 2)

    def test_no_shared_imports_between_builder_and_auditor(self) -> None:
        auditor_src = (HERE / "audit_pareto_frontier.py").read_text(encoding="utf-8")
        self.assertNotIn("import build_pareto_frontier", auditor_src)
        self.assertNotIn("from build_pareto_frontier", auditor_src)

    def test_ledger_done_sha256_matches_done_md(self) -> None:
        done_txt = (HERE / "done.md").read_text(encoding="utf-8").replace("\r\n", "\n")
        done_sha = hashlib.sha256(done_txt.encode("utf-8")).hexdigest()
        ledger = json.loads((HERE / "ledger.json").read_text(encoding="utf-8"))
        self.assertEqual(ledger["done_sha256"], done_sha)


if __name__ == "__main__":
    unittest.main()
