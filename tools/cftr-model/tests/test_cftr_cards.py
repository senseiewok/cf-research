"""Tests for cftr_cards.py, palette_v3.py, and build_traces.py lazy-JSON / chain-detection upgrades."""
from __future__ import annotations

import gzip
import importlib.util
import json
import sys
import tempfile
import unittest
from pathlib import Path

PKG = Path(__file__).resolve().parents[1]
REPO = PKG.parents[1]
sys.path.insert(0, str(PKG))

import cftr_cards  # noqa: E402
import palette_v3  # noqa: E402

_bt_spec = importlib.util.spec_from_file_location("build_traces", PKG / "build_traces.py")
bt = importlib.util.module_from_spec(_bt_spec)
_bt_spec.loader.exec_module(bt)


class CardGeneratorTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.rows = cftr_cards.load_citation_sheet()
        cls.cards = cftr_cards.build_all_cards(cls.rows)
        cls.by_id = {c["pdb_id"]: c for c in cls.cards}

    def test_curated_9_passes_and_soft_envelopes_and_unpublished_are_rejected(self):
        cftr_cards.validate_curated_ids(self.rows, cftr_cards.CURATED_9_IDS)
        self.assertEqual(len(self.cards), 24)
        for bad_id in ("8EJ1", "9DW4", "9DW7", "9Y1Q", "9Y4T", "DOES_NOT_EXIST"):
            with self.assertRaises(ValueError, msg=f"{bad_id} must be rejected from curated picker"):
                cftr_cards.validate_curated_ids(self.rows, ("6MSM", bad_id))

    def test_8eiq_uses_uniprot_numbering_and_documents_e1370q_offset(self):
        c = self.by_id["8EIQ"]
        self.assertIn("E1371Q", c["differences_uniprot"])
        self.assertIn("E1370Q", c["differences_uniprot"])
        self.assertTrue(any("F508del" in cav for cav in c["caveats"]))
        self.assertTrue(any("1371" in cav for cav in c["caveats"]))

    def test_unpublished_entries_have_no_doi_and_neutral_v470m_note(self):
        for pid in ("9Y1Q", "9Y4T"):
            c = self.by_id[pid]
            self.assertEqual(c["doi"], "")
            self.assertEqual(c["render_status"], "unpublished_table_only")
            self.assertFalse(c["peer_reviewed_paper"])
            joined = " ".join(c["caveats"])
            self.assertIn("not yet published", joined)
            self.assertIn("V470M", joined)
            self.assertNotIn("made by scientists at V470M", joined)

    def test_soft_envelopes_and_pka_and_inhibitor_caveats(self):
        for pid in ("8EJ1", "9DW4", "9DW7"):
            self.assertEqual(self.by_id[pid]["render_status"], "outline_only")
        self.assertTrue(any("PKA-C" in cav for cav in self.by_id["9DW9"]["caveats"]))
        self.assertTrue(any("laboratory inhibitor" in cav.lower() for cav in self.by_id["8UBR"]["caveats"]))

    def test_24_row_table_html_contains_all_ids_and_non_census_caption(self):
        html_out = cftr_cards.render_24_table_html(self.cards)
        self.assertIn("not a complete census or timeline", html_out)
        for pid in self.by_id:
            self.assertIn(pid, html_out)


class PaletteV3Tests(unittest.TestCase):
    def test_v3_palette_passes_ciede2000_across_all_cvd_modes(self):
        mins = palette_v3.check_palette_cvd(palette_v3.V3_LINEAR_RGB, min_de2000=9.5)
        self.assertGreaterEqual(mins["normal"], 12.0)
        self.assertGreaterEqual(mins["protan"], 9.8)
        self.assertGreaterEqual(mins["deutan"], 9.8)
        self.assertGreaterEqual(mins["tritan"], 9.8)
        self.assertEqual(palette_v3.V3_SRGB_HEX["TMD1"], "#8697E1")
        self.assertEqual(palette_v3.V3_SRGB_HEX["NBD1"], "#45B199")

    def test_ciede2000_hue_wrap_sharma_2005_pair(self):
        # Sharma, Wu & Dalal (2005) Table 1 pair 2 -> 2.0425, plus a wrap pair with h1p + h2p >= 360 deg
        de_wrap = palette_v3.ciede2000((50.0, 20.0, -3.5), (50.0, 20.0, 3.5))
        self.assertAlmostEqual(de_wrap, 4.6275, places=4)
        de_wrap_hi = palette_v3.ciede2000((50.0, 20.0, -1.0), (50.0, 20.0, 5.0))
        self.assertGreater(de_wrap_hi, 3.5)
        de_sharma = palette_v3.ciede2000((50.0, 2.6772, -79.7751), (50.0, 0.0, -82.7485))
        self.assertAlmostEqual(de_sharma, 2.0425, places=4)

    def test_old_v2_palette_fails_cvd_check(self):
        v2_old = {
            "TMD1": (0.40, 0.56, 0.74),
            "NBD1": (0.40, 0.62, 0.44),
            "R region": (0.60, 0.56, 0.50),
            "TMD2": (0.82, 0.68, 0.48),
            "NBD2": (0.78, 0.46, 0.52),
            "other CFTR": (0.86, 0.83, 0.77),
        }
        with self.assertRaises(ValueError):
            palette_v3.check_palette_cvd(v2_old, min_de2000=9.5)


class BuildTracesExtensionTests(unittest.TestCase):
    def test_read_cif_detects_chain_b_when_cftr_is_on_chain_b_and_single_row_seq_dif(self):
        lines = [
            "data_TEST9MXL",
            "_struct.title 'Synthetic chain B test'",
            "_exptl.method 'ELECTRON MICROSCOPY'",
            "_struct_ref_seq_dif.mon_id GLN",
            "_struct_ref_seq_dif.db_mon_id GLU",
            "_struct_ref_seq_dif.pdbx_seq_db_seq_num 1371",
            "_struct_ref_seq_dif.details 'engineered mutation'",
            "loop_",
            "_atom_site.group_PDB",
            "_atom_site.label_atom_id",
            "_atom_site.label_comp_id",
            "_atom_site.auth_asym_id",
            "_atom_site.auth_seq_id",
            "_atom_site.Cartn_x",
            "_atom_site.Cartn_y",
            "_atom_site.Cartn_z",
            "_atom_site.pdbx_PDB_model_num",
            "ATOM CA GLY A 1 0.0 0.0 0.0 1",
            "ATOM CA ALA B 10 1.0 2.0 3.0 1",
            "ATOM CA VAL B 11 4.0 5.0 6.0 1",
            "#",
        ]
        with tempfile.TemporaryDirectory() as td:
            p = Path(td) / "test.cif.gz"
            with gzip.open(p, "wt", encoding="utf-8") as fh:
                fh.write("\n".join(lines) + "\n")
            meta, ca, _ = bt.read_cif(p)
        self.assertEqual(meta["cftr_chain"], "B")
        self.assertEqual(sorted(ca), [10, 11])
        self.assertEqual(len(meta["differences"]), 1)
        self.assertEqual(meta["differences"][0]["position"], 1371)

    def test_generated_lazy_json_and_meta_exist_and_match_curated_9(self):
        lazy_dir = PKG / "web" / "data" / "cftr"
        meta_path = lazy_dir / "cftr-meta.json"
        self.assertTrue(meta_path.is_file(), "cftr-meta.json must exist")
        meta = json.loads(meta_path.read_text(encoding="utf-8"))
        self.assertEqual(tuple(meta["curated_9"]), cftr_cards.CURATED_9_IDS)
        self.assertEqual(len(meta["entries"]), 24)
        for pid in cftr_cards.CURATED_9_IDS:
            f = lazy_dir / f"{pid}.json"
            self.assertTrue(f.is_file(), f"Missing lazy JSON {f}")
            obj = json.loads(f.read_text(encoding="utf-8"))
            self.assertEqual(obj["id"], pid)
            self.assertGreater(obj["residues_traced"], 1000)


if __name__ == "__main__":
    unittest.main()
