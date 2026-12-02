"""Tests for the curated 9-structure CFTR lazy loader (web/cftr-loader.js) and viewer separation.

Offline tests verify:
- cftr-viewer.js contains zero network fetch / XHR / WebSocket / dynamic import calls.
- cftr-loader.js, cftr-viewer.js, cftr-page.js, and cftr-research.js contain zero innerHTML/eval sinks.
- web/data/cftr/cftr-meta.json curated_9 matches /^[0-9][A-Z0-9]{3}$/, excludes 8EJ1, and pairs with tracked <ID>.json files.
- V3_PART_COLOURS in web/cftr-loader.js matches palette_v3.py linear_to_srgb_unit outputs.

Browser tests (skipped when Playwright/Chromium is unavailable) verify lazy fetching,
#cftr-picks curated_9 rendering (excluding 8EJ1), #cftr-card UniProt numbering, and Film palette (v3) toggle."""
import json
import re
import sys
import threading
import unittest
from pathlib import Path

TESTS = Path(__file__).resolve().parent
PKG = TESTS.parent
WEB = PKG / "web"
DATA_DIR = WEB / "data" / "cftr"
sys.path.insert(0, str(PKG))
sys.path.insert(0, str(TESTS))

import palette_v3  # noqa: E402
from support import ARGS, Page, find_chrome, model_server, norm, sync_playwright  # noqa: E402


class StaticPurityAndParityTests(unittest.TestCase):
    def test_cftr_viewer_has_no_network_calls(self):
        js = (WEB / "cftr-viewer.js").read_text(encoding="utf-8")
        self.assertIsNone(
            re.search(r"\bfetch\(|XMLHttpRequest|navigator\.sendBeacon|new\s+WebSocket|\bimport\(", js),
            "cftr-viewer.js must remain free of network requests",
        )

    def test_viewer_scripts_have_no_unsafe_dom_or_eval_sinks(self):
        for name in ("cftr-viewer.js", "cftr-loader.js", "cftr-page.js", "cftr-research.js"):
            js = (WEB / name).read_text(encoding="utf-8")
            self.assertIsNone(
                re.search(r"\b(?:innerHTML|outerHTML|insertAdjacentHTML|eval)\b|\bnew\s+Function\b", js),
                f"{name} must not use unsafe HTML injection or eval sinks",
            )

    def test_cftr_card_css_uses_tokens_only(self):
        css = (WEB / "cftr-model.css").read_text(encoding="utf-8")
        card_block = css[css.index(".cftr-card {"):]
        self.assertNotIn("!", card_block, "cftr-card rules must not use !important")
        self.assertIsNone(re.search(r"#[0-9a-fA-F]{3,8}\b", card_block), "cftr-card CSS must use tokens only")

    def test_curated_9_manifest_and_json_files_exclude_8ej1(self):
        meta = json.loads((DATA_DIR / "cftr-meta.json").read_text(encoding="utf-8"))
        curated = meta["curated_9"]
        self.assertEqual(len(curated), 9)
        self.assertNotIn("8EJ1", curated)
        by_id = {e["pdb_id"]: e for e in meta["entries"]}
        self.assertEqual(by_id["8EJ1"]["render_status"], "outline_only")
        self.assertFalse(by_id["8EJ1"]["in_curated_9"])
        for pdb_id in curated:
            self.assertRegex(pdb_id, r"^[0-9][A-Z0-9]{3}$")
            entry = by_id[pdb_id]
            self.assertEqual(entry["render_status"], "curated_3d")
            self.assertTrue(entry["in_curated_9"])
            json_path = DATA_DIR / f"{pdb_id}.json"
            self.assertTrue(json_path.is_file(), f"Missing lazy JSON file for {pdb_id}")
            payload = json.loads(json_path.read_text(encoding="utf-8"))
            self.assertEqual(payload["id"], pdb_id)
            self.assertTrue(payload["segments"])

    def test_loader_v3_palette_matches_palette_v3_script(self):
        js = (WEB / "cftr-loader.js").read_text(encoding="utf-8")
        m = re.search(r"export const V3_PART_COLOURS = \[(.*?)\];", js, re.S)
        self.assertIsNotNone(m)
        tuples = [[float(x) for x in grp.split(",")] for grp in re.findall(r"\[([0-9.,\s]+)\]", m.group(1))]
        expected = [list(palette_v3.linear_to_srgb_unit(palette_v3.V3_LINEAR_RGB[k])) for k in ("TMD1", "NBD1", "TMD2", "NBD2")]
        self.assertEqual(len(tuples), 4)
        for got, exp in zip(tuples, expected):
            for a, b in zip(got, exp):
                self.assertAlmostEqual(a, b, places=3)


@unittest.skipIf(sync_playwright is None, "Playwright is not installed in this Python")
class CuratedLoaderBrowserTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        chrome = find_chrome()
        if not chrome:
            raise unittest.SkipTest("no Chromium found")
        cls.httpd = model_server.make_server(WEB, 0)
        threading.Thread(target=cls.httpd.serve_forever, daemon=True).start()
        cls.base = f"http://127.0.0.1:{cls.httpd.server_address[1]}/"
        cls.pw = sync_playwright().start()
        cls.browser = cls.pw.chromium.launch(executable_path=chrome, headless=True, args=ARGS)

    @classmethod
    def tearDownClass(cls):
        cls.browser.close()
        cls.pw.stop()
        cls.httpd.shutdown()
        cls.httpd.server_close()

    def test_curated_9_lazy_fetch_card_and_palette_toggle(self):
        p = Page(self.browser, self.base, viewport={"width": 1280, "height": 900})
        self.addCleanup(p.close)
        p.wait_drawn()
        p.wait_until(lambda: len(p.page.query_selector_all("#cftr-picks button")) == 9, "9 curated picker buttons")

        buttons = [b.inner_text().strip() for b in p.page.query_selector_all("#cftr-picks button")]
        meta = json.loads((DATA_DIR / "cftr-meta.json").read_text(encoding="utf-8"))
        self.assertEqual(buttons, meta["curated_9"])
        self.assertNotIn("8EJ1", buttons)
        self.assertFalse(any(u.endswith("/9DW9.json") or u.endswith("/8EIQ.json") for u in p.requests))

        p.page.click("#cftr-picks button[data-structure='9DW9']")
        p.wait_until(lambda: p.state()["structure"] == "9DW9", "9DW9 lazy load")
        self.assertTrue(any(u.endswith("/data/cftr/9DW9.json") for u in p.requests))
        card_text = norm(p.page.inner_text("#cftr-card"))
        self.assertIn("9DW9", card_text)
        self.assertIn("E1371Q", card_text)

        p.page.click("#cftr-picks button[data-structure='8EIQ']")
        p.wait_until(lambda: p.state()["structure"] == "8EIQ", "8EIQ lazy load")
        self.assertTrue(any(u.endswith("/data/cftr/8EIQ.json") for u in p.requests))
        card_eiq = norm(p.page.inner_text("#cftr-card"))
        self.assertIn("8EIQ", card_eiq)
        self.assertIn("E1371Q", card_eiq)
        self.assertIn("Trikafta", norm(p.page.inner_text("#cftr-readout")))

        toggle = p.page.locator("#cftr-palette-toggle")
        self.assertEqual(toggle.get_attribute("aria-pressed"), "false")
        toggle.click()
        self.assertEqual(toggle.get_attribute("aria-pressed"), "true")
        toggle.click()
        self.assertEqual(toggle.get_attribute("aria-pressed"), "false")
        missing = [m for m in p.problems if "status of 404" in m]
        self.assertEqual([m for m in p.problems if m not in missing], [])
        self.assertLessEqual(len(missing), 1, p.problems)


if __name__ == "__main__":
    unittest.main()
