"""Integrity tests for films/measured-shapes-cftr/ non-binary companion archive."""
from __future__ import annotations

import json
import re
import subprocess
import sys
import unittest
from pathlib import Path

PKG = Path(__file__).resolve().parents[1]
REPO = PKG.parents[1]
FILM_DIR = REPO / "films" / "measured-shapes-cftr"

FORBIDDEN_BINARY_EXTS = {".mp4", ".mov", ".avi", ".mkv", ".png", ".jpg", ".jpeg", ".webp", ".wav", ".mp3", ".blend", ".gz"}
FORBIDDEN_LOCAL_PATH_RX = re.compile(r"(?:[A-Za-z]:\\|/Users/|/home/|AppData\\Local\\)", re.I)
FORBIDDEN_ES_TOKENS = ("ordenador", "fichero", "vosotros", "vosotras", "zumo", "gafas", "teléfono móvil", "asesoramiento médico")


class FilmArtifactsTests(unittest.TestCase):
    def test_24_citation_rows_match_24_provenance_hashes(self):
        sheet = json.loads((FILM_DIR / "citation-sheet.json").read_text(encoding="utf-8"))
        prov = json.loads((FILM_DIR / "provenance.json").read_text(encoding="utf-8"))
        self.assertEqual(len(sheet), 24)
        self.assertEqual(len(prov), 24)
        sheet_ids = {r["pdb_id"] for r in sheet}
        prov_ids = {r["file"].split(".")[0] for r in prov}
        self.assertEqual(sheet_ids, prov_ids)
        for r in prov:
            self.assertRegex(r["sha256"], r"^[0-9a-f]{64}$")
        for r in sheet:
            if not r["peer_reviewed_paper"]:
                self.assertEqual(r["doi"], "")
            if r["resolution_A"] >= 6.0:
                self.assertEqual(r["render"], "soft envelope")

    def test_no_binary_files_and_no_local_paths_in_film_dir(self):
        for p in FILM_DIR.rglob("*"):
            if not p.is_file():
                continue
            self.assertNotIn(p.suffix.lower(), FORBIDDEN_BINARY_EXTS, f"Binary file not allowed in git: {p}")
            txt = p.read_text(encoding="utf-8")
            self.assertIsNone(FORBIDDEN_LOCAL_PATH_RX.search(txt), f"Local filesystem path leaked in {p}")

    def test_spanish_captions_follow_es_mx_rules(self):
        for name in ("captions_es-MX.srt", "transcript_described_es-MX.md"):
            txt = (FILM_DIR / "captions" / name).read_text(encoding="utf-8").lower()
            self.assertIn("asesoría médica", txt, f"{name} must use asesoría médica")
            for bad in FORBIDDEN_ES_TOKENS:
                self.assertNotIn(bad, txt, f"{name} contains forbidden token {bad!r}")

    def test_palette_cvd_v3_script_passes(self):
        r = subprocess.run([sys.executable, str(FILM_DIR / "palette_cvd_v3.py")], capture_output=True, text=True)
        self.assertEqual(r.returncode, 0, r.stdout + r.stderr)


if __name__ == "__main__":
    unittest.main()
