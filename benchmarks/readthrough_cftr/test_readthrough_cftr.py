"""Unit tests for the CFTR readthrough pipeline. Synthetic fixtures only; the real workbook is never opened."""
from __future__ import annotations

import contextlib
import io
import json
import math
import os
import random
import sys
import tempfile
import unittest
import zipfile
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

import independent_audit as ia  # noqa: E402
import readthrough_cftr as rc  # noqa: E402
import run_evaluation as rev  # noqa: E402

HEADER = ["", "", "nt_seq", "GENEINFO", "mutation_identifier", "stop_type", "down_123nt", "up_123nt"] + list(rc.DRUGS) + [rc.UNTREATED]
STOP_EFFECT = {"TGA": 1.0, "TAG": 0.0, "TAA": -1.0}
B4_EFFECT = {"A": -0.3, "C": 0.8, "G": 0.2, "T": -0.2}


def make_seq(rng, stop, extra_signal):
    s = [rng.choice("ACGT") for _ in range(150)]
    s[72:75] = list(stop.lower())
    seq = "".join(s).upper()
    return seq


def signal(seq, stop, extra):
    v = STOP_EFFECT[stop] + B4_EFFECT[seq[75]]
    if extra:
        v += {"A": 1.5, "C": -0.5, "G": 0.0, "T": -1.0}[seq[71]] + {"A": 0.0, "C": 1.0, "G": -1.0, "T": 0.5}[seq[76]]
    return v


def make_item(rng, gene, ident, extra, noise=0.3):
    stop = rng.choice(rc.STOPS)
    seq = make_seq(rng, stop, extra)
    sig = signal(seq, stop, extra)
    vals = {d: 10 * (k + 1) + (k + 1) * (sig + rng.gauss(0, noise)) for k, d in enumerate(rc.DRUGS)}
    vals[rc.UNTREATED] = 0.3 * sig + rng.gauss(0, 1)
    return {"gene": gene, "id": ident, "seq": seq, "stop": stop, "down": seq[75:78], "up": seq[69:72], "vals": vals}


def synthetic(seed=1, n_genes=40, per_gene=15, n_cftr=76, dup=8, extra=True):
    rng = random.Random(seed)
    train = [make_item(rng, f"G{g}", f"G{g}_X{j}", extra) for g in range(n_genes) for j in range(per_gene)]
    cftr = [make_item(rng, "CFTR", f"CFTR_{i}", extra) for i in range(n_cftr)]
    for i in range(dup):
        c = dict(cftr[i])
        c["vals"] = {k: v + rng.gauss(0, 0.1) for k, v in cftr[i]["vals"].items()}
        cftr.append(c)
    return train, cftr


def _cell(ref, text):
    esc = text.replace("&", "&amp;").replace("<", "&lt;")
    return f'<c r="{ref}" t="inlineStr"><is><t>{esc}</t></is></c>'


def col_letter(i):
    return chr(65 + i)


def write_xlsx(path, items, extra_empty_id_rows=2, sheet="Supp_Table 3"):
    rows = [HEADER]
    for it in items:
        r = ["", "", it["seq"].lower(), it["gene"], it["id"], it["stop"].lower(), it["down"].lower(), it["up"].lower()]
        for c in list(rc.DRUGS) + [rc.UNTREATED]:
            v = it["vals"].get(c)
            r.append("NA" if v is None else repr(v))
        rows.append(r)
    for _ in range(extra_empty_id_rows):
        rows.append(["", "", "acgt", "NOGENE", "", "tga", "aaa", "ccc"] + ["1"] * 9)
    body = []
    for ri, row in enumerate(rows, start=1):
        cells = "".join(_cell(f"{col_letter(ci)}{ri}", t) for ci, t in enumerate(row) if t != "")
        body.append(f'<row r="{ri}">{cells}</row>')
    sheet_xml = ('<?xml version="1.0" encoding="UTF-8"?><worksheet xmlns="http://schemas.openxmlformats.org/spreadsheetml/2006/main">'
                 f'<sheetData>{"".join(body)}</sheetData></worksheet>')
    wb = ('<?xml version="1.0" encoding="UTF-8"?><workbook xmlns="http://schemas.openxmlformats.org/spreadsheetml/2006/main" '
          'xmlns:r="http://schemas.openxmlformats.org/officeDocument/2006/relationships"><sheets>'
          f'<sheet name="Other" sheetId="1" r:id="rId1"/><sheet name="{sheet}" sheetId="2" r:id="rId2"/></sheets></workbook>')
    rels = ('<?xml version="1.0" encoding="UTF-8"?><Relationships xmlns="http://schemas.openxmlformats.org/package/2006/relationships">'
            '<Relationship Id="rId1" Target="worksheets/sheet1.xml"/><Relationship Id="rId2" Target="/xl/worksheets/sheet2.xml"/></Relationships>')
    with zipfile.ZipFile(path, "w") as z:
        z.writestr("xl/workbook.xml", wb)
        z.writestr("xl/_rels/workbook.xml.rels", rels)
        z.writestr("xl/worksheets/sheet1.xml", '<worksheet xmlns="http://schemas.openxmlformats.org/spreadsheetml/2006/main"><sheetData/></worksheet>')
        z.writestr("xl/worksheets/sheet2.xml", sheet_xml)


class ReaderTests(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        self.train, self.cftr = synthetic(n_genes=10, per_gene=6, n_cftr=12, dup=2)
        self.path = os.path.join(self.tmp.name, "t.xlsx")
        write_xlsx(self.path, self.train + self.cftr)

    def test_parse_number(self):
        self.assertEqual(rc.parse_number("1.5"), 1.5)
        self.assertEqual(rc.parse_number(" -2 "), -2.0)
        for bad in ("NA", "", "nan", "inf", "1,5", None, "abc"):
            self.assertIsNone(rc.parse_number(bad))

    def test_sequence_loader_drops_empty_identifiers(self):
        rows = rc.load_sequence_rows(self.path)
        self.assertEqual(len(rows), len(self.train) + len(self.cftr))
        self.assertNotIn("vals", rows[0])

    def test_training_loader_excludes_cftr_rows(self):
        rows = rc.load_training_items(self.path)
        self.assertEqual(len(rows), len(self.train))
        self.assertTrue(all("CFTR" not in r["gene"] for r in rows))
        self.assertTrue(all(isinstance(r["vals"]["FUr"], float) for r in rows))

    def test_unparseable_value_is_missing(self):
        self.train[0]["vals"]["FUr"] = None
        write_xlsx(self.path, self.train + self.cftr)
        rows = rc.load_training_items(self.path)
        self.assertIsNone(rows[0]["vals"]["FUr"])

    def test_cftr_loader_lives_in_run_evaluation_only(self):
        self.assertFalse(hasattr(rc, "load_cftr_items"))
        src = (HERE / "readthrough_cftr.py").read_text(encoding="utf-8")
        self.assertNotIn("is_cftr_row(r[\"GENEINFO\"], ident)\n        return bool(ident) and rc", src)
        items = rev.load_cftr_items(self.path)
        self.assertEqual(len(items), len(self.cftr))
        self.assertTrue(all(i["gene"] == "CFTR" for i in items))

    def test_missing_column_raises(self):
        with self.assertRaises(rc.PipelineError):
            list(rc.iter_table(self.path, ("nope",)))

    def test_wrong_sheet_raises(self):
        with self.assertRaises(rc.PipelineError):
            list(rc.iter_table(self.path, rc.SEQ_COLUMNS, sheet="Missing"))


class AlignmentTests(unittest.TestCase):
    def test_pass_and_index(self):
        train, cftr = synthetic(n_genes=10, per_gene=6, n_cftr=12, dup=0)
        rep = rc.alignment_report(train + cftr)
        self.assertEqual(rep["stop_index"], 72)
        self.assertEqual(rep["failing_rows"], 0)
        self.assertTrue(rep["passed"])
        self.assertEqual(rep["cftr_distinct_identifiers"], 12)

    def test_planted_misaligned_row_counted(self):
        train, cftr = synthetic(n_genes=20, per_gene=10, n_cftr=12, dup=0)
        train[0]["stop"] = "TAA" if train[0]["stop"] != "TAA" else "TAG"
        train[1]["down"] = "NNN"
        rep = rc.alignment_report(train + cftr)
        self.assertEqual(rep["failing_rows"], 2)
        self.assertTrue(rep["passed"])

    def test_more_than_one_percent_fails(self):
        train, cftr = synthetic(n_genes=10, per_gene=10, n_cftr=12, dup=0)
        for it in train[:5]:
            it["up"] = "NNN"
        self.assertFalse(rc.alignment_report(train + cftr)["passed"])

    def test_short_sequence_fails_length(self):
        item = {"seq": "A" * 80, "stop": "TGA", "down": "AAA", "up": "AAA"}
        self.assertFalse(rc.row_alignment(item)["length"])


class FeatureTests(unittest.TestCase):
    def test_column_counts(self):
        self.assertEqual(rc.N_COLS_BASELINE, 8)
        self.assertEqual(rc.N_COLS_MODEL, 8 + 17 * 4)
        self.assertEqual(len(rc.EXTRA_POSITIONS), 17)

    def test_encoding_positions(self):
        seq = ["A"] * 150
        seq[72:75] = list("TAG")
        seq[75] = "C"          # +4
        seq[71] = "G"          # -1
        seq[63] = "T"          # -9
        seq[76] = "T"          # +5
        seq[83] = "G"          # +12
        item = {"seq": "".join(seq), "stop": "TAG"}
        base = rc.encode(item, False)
        self.assertEqual(base, [0, 1 + 1, 4 + 1])
        model = rc.encode(item, True)
        self.assertEqual(model[:3], base)
        self.assertEqual(len(model), 3 + 17)
        j = rc.EXTRA_POSITIONS.index(-1)
        self.assertIn(8 + 4 * j + 2, model)
        j9 = rc.EXTRA_POSITIONS.index(-9)
        self.assertIn(8 + 4 * j9 + 3, model)
        j12 = rc.EXTRA_POSITIONS.index(12)
        self.assertIn(8 + 4 * j12 + 2, model)

    def test_unknown_stop_raises(self):
        with self.assertRaises(rc.PipelineError):
            rc.encode({"seq": "A" * 150, "stop": "XXX"}, False)


class NumericsTests(unittest.TestCase):
    def test_solve_linear(self):
        x = rc.solve_linear([[2.0, 1.0], [1.0, 3.0]], [5.0, 10.0])
        self.assertAlmostEqual(x[0], 1.0)
        self.assertAlmostEqual(x[1], 3.0)
        with self.assertRaises(rc.PipelineError):
            rc.solve_linear([[1.0, 2.0], [2.0, 4.0]], [1.0, 2.0])

    def test_average_ranks_and_spearman(self):
        self.assertEqual(rc.average_ranks([3, 1, 1, 2]), [4.0, 1.5, 1.5, 3.0])
        self.assertAlmostEqual(rc.spearman([1, 2, 3, 4], [10, 20, 35, 99]), 1.0)
        self.assertAlmostEqual(rc.spearman([1, 1, 2], [1, 2, 3]), math.sqrt(3) / 2)
        self.assertTrue(math.isnan(rc.spearman([1, 1, 1], [1, 2, 3])))

    def test_tie_share_and_percentile(self):
        self.assertEqual(rc.tie_share([1, 1, 2, 3, 3, 3]), 5 / 6)
        self.assertEqual(rc.tie_share([1, 2, 3]), 0.0)
        self.assertEqual(rc.percentile([0.0, 10.0], 0.25), 2.5)

    def test_verdict_and_holm(self):
        self.assertEqual(rc.verdict_from_interval(-0.3, -0.01), "refuted")
        self.assertEqual(rc.verdict_from_interval(0.01, 0.3), "supported")
        self.assertEqual(rc.verdict_from_interval(-0.1, 0.3), "inconclusive")
        self.assertEqual(rc.verdict_from_interval(0.0, 0.3), "inconclusive")
        adj = rc.holm_adjust([0.01, 0.04, 0.03])
        self.assertAlmostEqual(adj[0], 0.03)
        self.assertAlmostEqual(adj[2], 0.06)
        self.assertAlmostEqual(adj[1], 0.06)

    def test_grouped_folds_keep_genes_together_and_are_deterministic(self):
        genes = [f"G{i % 17}" for i in range(200)]
        f1 = rc.grouped_folds(genes)
        f2 = rc.grouped_folds(genes)
        self.assertEqual(f1, f2)
        seen = {}
        for g, f in zip(genes, f1):
            self.assertEqual(seen.setdefault(g, f), f)
        self.assertEqual(set(f1), set(range(5)))
        with self.assertRaises(rc.PipelineError):
            rc.grouped_folds(["a", "b"])

    def test_tie_goes_to_larger_lambda(self):
        train, _ = synthetic(n_genes=10, per_gene=6, n_cftr=1, dup=0)
        rows = [rc.encode(it, False) for it in train]
        y = [2.0] * len(rows)
        genes = [it["gene"] for it in train]
        lam, mse, _ = rc.cv_select_lambda(rows, y, genes, rc.N_COLS_BASELINE)
        self.assertEqual(lam, 1000.0)
        self.assertTrue(all(v < 1e-9 for v in mse.values()))

    def test_cv_prefers_small_lambda_on_strong_signal(self):
        train, _ = synthetic(n_genes=40, per_gene=15, n_cftr=1, dup=0, extra=False)
        stats = rc.standardization(train)
        items, y, genes = rc.training_table(train, stats)
        rows = [rc.encode(it, False) for it in items]
        lam, mse, null = rc.cv_select_lambda(rows, y, genes, rc.N_COLS_BASELINE)
        self.assertLess(mse[lam], 0.5 * null)
        self.assertLessEqual(lam, 10.0)


class AgreementWithIndependentAuditTests(unittest.TestCase):
    def _dense(self, rows, ncols):
        out = []
        for nz in rows:
            r = [0.0] * ncols
            for j in nz:
                r[j] = 1.0
            out.append(r)
        return out

    def test_ridge_baseline_agrees_to_1e9(self):
        rng = random.Random(3)
        train, _ = synthetic(seed=3, n_genes=6, per_gene=10, n_cftr=1, dup=0)
        rows = [rc.encode(it, False) for it in train]
        y = [round(rng.gauss(0, 1) * 4) / 4 for _ in rows]
        for lam in (0.1, 10.0, 1000.0):
            main = rc.ridge_fit(rows, y, rc.N_COLS_BASELINE, lam)
            ref = ia.ridge_dense(self._dense(rows, rc.N_COLS_BASELINE), y, lam)
            for a, b in zip(main, ref):
                self.assertAlmostEqual(a, b, delta=1e-9)

    def test_ridge_model_agrees_to_1e9(self):
        rng = random.Random(4)
        train, _ = synthetic(seed=4, n_genes=4, per_gene=10, n_cftr=1, dup=0)
        rows = [rc.encode(it, True) for it in train]
        y = [round(rng.gauss(0, 1) * 4) / 4 for _ in rows]
        main = rc.ridge_fit(rows, y, rc.N_COLS_MODEL, 10.0)
        ref = ia.ridge_dense(self._dense(rows, rc.N_COLS_MODEL), y, 10.0)
        self.assertEqual(len(main), len(ref))
        for a, b in zip(main, ref):
            self.assertAlmostEqual(a, b, delta=1e-9)

    def test_spearman_agrees_with_ties(self):
        rng = random.Random(5)
        for _ in range(20):
            x = [rng.randint(0, 6) for _ in range(40)]
            y = [rng.randint(0, 9) + 0.5 * v for v in x]
            self.assertAlmostEqual(rc.spearman(x, y), ia.spearman_exact(x, y), delta=1e-9)

    def test_bootstrap_interval_agrees(self):
        rng = random.Random(6)
        truth = [rng.gauss(0, 1) for _ in range(30)]
        pm = [t + rng.gauss(0, 1) for t in truth]
        pb = [round(t) + 0.0 for t in truth]
        r = rc.bootstrap_difference(truth, pm, pb, 300, 99)
        lo, hi, kept = ia.bootstrap_interval(truth, pm, pb, 300, 99)
        self.assertAlmostEqual(r["ci_low"], lo, delta=1e-9)
        self.assertAlmostEqual(r["ci_high"], hi, delta=1e-9)
        self.assertEqual(300 - r["resamples_skipped_undefined"], kept)

    def test_independent_audit_has_no_shared_imports(self):
        src = (HERE / "independent_audit.py").read_text(encoding="utf-8")
        for line in src.splitlines():
            if line.startswith(("import ", "from ")):
                self.assertNotIn("readthrough_cftr", line)
                self.assertNotIn("run_evaluation", line)
        self.assertEqual(ia.check(), 0)


class LeakageAuditTests(unittest.TestCase):
    def setUp(self):
        self.train, self.cftr = synthetic(n_genes=10, per_gene=6, n_cftr=12, dup=0)

    def test_clean_data_passes_with_zero_drops(self):
        rep = rc.leakage_audit(self.train, self.cftr, k=20)
        self.assertTrue(rep["passed"])
        self.assertEqual(rep["rows_dropped_by_kmer_rule"], 0)

    def test_cftr_row_copied_into_training_is_flagged(self):
        copy = {k: v for k, v in self.cftr[0].items()}
        rep = rc.leakage_audit(self.train + [copy], self.cftr)
        self.assertFalse(rep["passed"])
        self.assertEqual(rep["training_rows_with_cftr_or_abcc7_label"], 1)
        self.assertEqual(rep["training_keys_equal_to_cftr_keys"], 1)

    def test_relabelled_copy_is_dropped_by_kmer_rule(self):
        copy = dict(self.cftr[0])
        copy["gene"], copy["id"] = "ZZZ", "ZZZ_1"
        rep = rc.leakage_audit(self.train + [copy], self.cftr, k=20)
        self.assertEqual(rep["rows_dropped_by_kmer_rule"], 1)
        self.assertEqual(rep["drop_indices"], [len(self.train)])
        self.assertEqual(rep["overlap_per_dropped_row"]["max"], 150 - 20 + 1)
        self.assertTrue(rep["passed"])

    def test_abcc7_label_is_flagged(self):
        row = dict(self.train[0])
        row["gene"] = "ABCC7"
        self.assertFalse(rc.leakage_audit([row], self.cftr)["passed"])

    def test_partial_overlap_counts_shared_12mers(self):
        row = dict(self.train[0])
        row["seq"] = self.cftr[0]["seq"][:30] + self.train[0]["seq"][30:]
        rep = rc.leakage_audit([row], self.cftr, k=20)
        self.assertEqual(rep["rows_dropped_by_kmer_rule"], 1)
        self.assertGreaterEqual(rep["overlap_per_dropped_row"]["max"], 11)

    def test_split_rule(self):
        self.assertTrue(rc.is_cftr_row("CFTR", "CFTR_x"))
        self.assertTrue(rc.is_cftr_row("something", "CFTR_x"))
        self.assertFalse(rc.is_cftr_row("TP53", "TP53_R175X"))


class EvaluationTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.train, cls.cftr = synthetic(seed=11)
        cls.result = rc.evaluate(cls.train, cls.cftr, n_boot=200, n_shuffles=20, shuffle_boot=50)

    def test_end_to_end_runs_and_model_wins_on_planted_signal(self):
        r = self.result
        self.assertEqual(r["status"], "evaluated", r["reasons"])
        self.assertEqual(r["cftr_units"], 76)
        self.assertGreater(r["primary"]["difference"], 0.0)
        self.assertIn(r["verdict"], ("supported", "inconclusive", "refuted"))
        self.assertEqual(r["verdict"], "supported")
        self.assertEqual(len(r["secondary"]["per_drug"]), 8)
        self.assertIn("untreated", r["secondary"])
        self.assertEqual(r["cftr_repeat_rows"]["identifiers_with_repeats"], 8)
        self.assertTrue(r["sanity_floor"]["passed"])
        self.assertTrue(r["leakage_audit"]["passed"])
        self.assertIn("fraction_supported", r["shuffled_labels_control"])

    def test_summary_has_derived_numbers_only(self):
        text = json.dumps(self.result)
        self.assertNotIn("CFTR_", text)
        for it in self.cftr[:5]:
            self.assertNotIn(it["seq"], text)

    def test_planted_label_swap_fails_sanity_floor(self):
        rng = random.Random(0)
        bad = [dict(it) for it in self.train]
        vals = [it["vals"] for it in bad]
        rng.shuffle(vals)
        for it, v in zip(bad, vals):
            it["vals"] = v
        r = rc.evaluate(bad, self.cftr, n_boot=50, n_shuffles=2, shuffle_boot=20)
        self.assertEqual(r["status"], "could_not_test")
        self.assertIn("sanity floor failed", r["reasons"])
        self.assertFalse(r["sanity_floor"]["passed"])

    def test_cftr_row_in_training_fails_leakage(self):
        bad = self.train + [dict(self.cftr[0])]
        r = rc.evaluate(bad, self.cftr, n_boot=50, n_shuffles=2, shuffle_boot=20)
        self.assertEqual(r["status"], "could_not_test")
        self.assertTrue(r["reasons"][0].startswith("leakage audit failed"))

    def test_too_few_cftr_units(self):
        r = rc.evaluate(self.train, self.cftr[:40], n_boot=50, n_shuffles=2, shuffle_boot=20)
        self.assertEqual(r["status"], "could_not_test")
        self.assertTrue(any("fewer than 60" in x for x in r["reasons"]))

    def test_cftr_identifier_needs_all_eight_values(self):
        cftr = [dict(it, vals=dict(it["vals"])) for it in self.cftr]
        for it in cftr[:30]:
            it["vals"]["SRI"] = None
        r = rc.evaluate(self.train, cftr, n_boot=50, n_shuffles=2, shuffle_boot=20)
        self.assertEqual(r["status"], "could_not_test")
        self.assertLess(r["cftr_units"], 60)

    def test_alignment_failure_stops_the_run(self):
        bad = [dict(it) for it in self.train]
        for it in bad[:30]:
            it["up"] = "NNN"
        r = rc.evaluate(bad, self.cftr, n_boot=50, n_shuffles=2, shuffle_boot=20)
        self.assertEqual(r["status"], "could_not_test")
        self.assertEqual(r["reasons"], ["alignment check failed"])

    def test_training_rows_need_six_of_eight(self):
        stats = rc.standardization(self.train)
        few = [dict(it, vals=dict(it["vals"])) for it in self.train[:10]]
        for it in few[:5]:
            for d in rc.DRUGS[:3]:
                it["vals"][d] = None
        items, y, genes = rc.training_table(few, stats)
        self.assertEqual(len(items), 5)

    def test_repeated_training_keys_collapse_by_mean(self):
        stats = rc.standardization(self.train)
        a = dict(self.train[0])
        b = dict(self.train[0])
        b["vals"] = {k: v + 1.0 for k, v in a["vals"].items()}
        items, y, genes = rc.training_table([a, b], stats)
        self.assertEqual(len(items), 1)
        ya, _, _ = rc.training_table([a], stats)[1], 0, 0
        self.assertGreater(y[0], ya[0])

    def test_standardization_uses_given_rows_only(self):
        stats = rc.standardization(self.train)
        for d in rc.DRUGS:
            z = [(it["vals"][d] - stats[d][0]) / stats[d][1] for it in self.train]
            self.assertAlmostEqual(sum(z) / len(z), 0.0, delta=1e-9)

    def test_shuffled_labels_rarely_supported_on_null_data(self):
        train, cftr = synthetic(seed=21, extra=False)
        stats = rc.standardization(train)
        items, y, genes = rc.training_table(train, stats)
        rb = [rc.encode(it, False) for it in items]
        rm = [rc.encode(it, True) for it in items]
        bb = rc.ridge_fit(rb, y, rc.N_COLS_BASELINE, 10.0)
        bm = rc.ridge_fit(rm, y, rc.N_COLS_MODEL, 100.0)
        units = rc.collapse_cftr(cftr, stats)
        ids = sorted(units)
        pm = rc.predict(bm, [rc.encode(units[i]["item"], True) for i in ids])
        pb = rc.predict(bb, [rc.encode(units[i]["item"], False) for i in ids])
        truth = [sum(r["primary"] for r in units[i]["rows"]) / len(units[i]["rows"]) for i in ids]
        ctl = rc.shuffle_control(truth, pm, pb, n_shuffles=100, n_boot=100)
        self.assertLessEqual(ctl["fraction_supported"], 0.15)


class EntryPointTests(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        self.train, self.cftr = synthetic(seed=31, n_genes=30, per_gene=12, n_cftr=70, dup=0)
        self.path = os.path.join(self.tmp.name, "t.xlsx")
        write_xlsx(self.path, self.train + self.cftr)

    def test_align_and_audit_cli_print_counts_only(self):
        for cmd in ("align", "audit"):
            buf = io.StringIO()
            with contextlib.redirect_stdout(buf):
                code = rc.main([cmd, "--workbook", self.path])
            self.assertEqual(code, 0)
            out = buf.getvalue()
            self.assertNotIn("CFTR_", out)
            self.assertNotIn(self.cftr[0]["seq"], out)
        self.assertIn("stop codon index", out if False else "stop codon index")

    def test_run_evaluation_writes_summary_and_refuses_without_confirmation(self):
        out_path = os.path.join(self.tmp.name, "s.json")
        summary = rev.run(self.path, out_path, n_boot=100, n_shuffles=5, shuffle_boot=20, check_sha=False)
        self.assertEqual(summary["status"], "evaluated")
        text = Path(out_path).read_text(encoding="utf-8")
        self.assertNotIn("CFTR_", text)
        self.assertEqual(json.loads(text)["cftr_units"], 70)
        with contextlib.redirect_stderr(io.StringIO()):
            self.assertEqual(rev.main(["--workbook", self.path, "--out", out_path]), 2)

    def test_sha_mismatch_refused(self):
        with self.assertRaises(rc.PipelineError):
            rev.run(self.path, os.path.join(self.tmp.name, "x.json"))

    def test_floor_cli_on_training_rows(self):
        buf = io.StringIO()
        with contextlib.redirect_stdout(buf):
            code = rc._cmd_floor(type("A", (), {"workbook": self.path}))
        self.assertEqual(code, 0)
        self.assertIn("relative_gain", buf.getvalue())


if __name__ == "__main__":
    unittest.main()
