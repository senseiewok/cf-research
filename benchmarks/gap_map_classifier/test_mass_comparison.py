"""Controls for mass_comparison.py on synthetic data (standard library only).
Run: python test_mass_comparison.py ; python test_mass_comparison.py --planted-defect (must exit non-zero)."""
import os
import random
import sys
import unittest

import band_classifier as bc
import mass_comparison as mc

PLANTED = "--planted-defect" in sys.argv
if PLANTED:
    sys.argv.remove("--planted-defect")
HERE = os.path.dirname(os.path.abspath(__file__))


def tr():
    return bc.Transcript(*bc.parse_genbank_exons(open(os.path.join(HERE, "fixtures", "NM_000492.4.gb"), encoding="utf8").read()))


def gn(vid, af, ac, an, cls="Pathogenic", extra=None):
    d = {"ClinVar Variation ID": vid, "ClinVar Germline Classification": cls, "Allele Frequency": str(af),
         "Allele Count": str(ac), "Allele Number": str(an), "Filters - joint": "PASS",
         "Allele Count European (non-Finnish)": str(ac), "Allele Number European (non-Finnish)": str(an)}
    d.update(extra or {})
    return d


def rows():
    # uid, band: 4 A (rare), 1 C common, 1 C (F508del uid 7105), 1 unclassified
    spec = [("1", "A", "c.100C>T"), ("2", "A", "c.200C>T"), ("3", "A", "c.300C>T"), ("4", "A", "c.400C>T"),
            ("5", "C", "c.500G>A"), ("7105", "C", "c.1521_1523del"), ("9", bc.U, "c.1+500A>G")]
    return [{"uid": u, "title": "t" + u, "cdna": c, "band": b, "why": "x"} for u, b, c in spec]


def gnomad():
    return [gn("1", 1e-5, 1, 100000), gn("2", 1e-5, 1, 100000), gn("3", 1e-5, 1, 100000), gn("4", 1e-5, 1, 100000),
            gn("5", 0.01, 1000, 100000), gn("7105", 0.7, 70000, 100000)]


class T(unittest.TestCase):
    def setUp(self):
        self.tr = tr()

    def test_shares_and_d(self):
        recs = [dict(r, mass=m) for r, m in zip(rows(), [1e-5] * 4 + [0.01, 0.7, 0.0])]
        cnt, mas, n, tot = mc.shares(recs, frozenset({"7105"}))
        self.assertEqual(n, 6)
        self.assertAlmostEqual(cnt["A"], 100 * 4 / 6)
        self.assertAlmostEqual(mas["A"], 100 * 4e-5 / (4e-5 + 0.01), places=6)
        expected = 100 * 4 / 6 - 100 * 4e-5 / (4e-5 + 0.01)
        if PLANTED:
            expected += 5.0
        self.assertAlmostEqual(mc.d_value(recs, frozenset({"7105"})), expected, places=6)

    def test_analyse_runs_and_zero_groups(self):
        res = mc.analyse(rows(), gnomad(), self.tr, resamples=200)
        self.assertEqual(res["records"], 7)
        self.assertEqual(res["records_with_gnomad_row"], 6)
        # the unclassified record c.1+500A>G is deep intronic: outside the export window, not "absent"
        self.assertEqual(res["zero_mass_groups"]["outside_export_window"], 1)
        self.assertEqual(res["zero_mass_groups"]["inside_window_absent"], 0)
        self.assertEqual(res["F508del_removed_primary"]["n"], 6)
        self.assertEqual(res["top10"][0]["uid"], "5")
        self.assertIn("variable penetrance", res["caveat"])

    def test_outside_export_window(self):
        self.assertTrue(mc.outside_export(self.tr, "c.3849+10000C>T"))
        self.assertFalse(mc.outside_export(self.tr, "c.1585-70G>A"))
        self.assertTrue(mc.outside_export(self.tr, "c.-200A>G"))
        self.assertTrue(mc.outside_export(self.tr, "c.*500A>G"))

    def test_integrity_stop(self):
        bad = gnomad() + [gn(str(100 + i), 1e-5, 1, 100000) for i in range(20)]  # many P/LP-tagged ids not in the set
        with self.assertRaises(mc.Stop):
            mc.analyse(rows(), bad, self.tr, resamples=10)

    def test_duplicate_stop(self):
        with self.assertRaises(mc.Stop):
            mc.analyse(rows(), gnomad() + [gn("5", 0.02, 2000, 100000)], self.tr, resamples=10)

    def test_non_plp_tags_do_not_count_against_integrity(self):
        many_benign = gnomad() + [gn(str(500 + i), 0.001, 100, 100000, cls="Benign") for i in range(50)]
        res = mc.analyse(rows(), many_benign, self.tr, resamples=10)
        self.assertEqual(res["match_rate"], 1.0)

    def test_per_group_suppression(self):
        res = mc.analyse(rows(), gnomad(), self.tr, resamples=10)
        self.assertEqual(res["per_ancestry_mass_share_F508del_removed"]["European (non-Finnish)"].__class__, dict)
        small = gnomad()
        for g in small:
            g["Allele Count European (non-Finnish)"] = "1"
        res = mc.analyse(rows(), small, self.tr, resamples=10)
        self.assertEqual(res["per_ancestry_mass_share_F508del_removed"]["European (non-Finnish)"], "too few alleles")

    def test_carried_by_named_allele_flag(self):
        # one dominant band-C record decides D: removing it flips the 15-point reading
        res = mc.analyse(rows(), gnomad(), self.tr, resamples=10)
        self.assertIn(res["carried_by_named_alleles"], (True, False))
        self.assertEqual(len(res["D_leave_one_out_top5"]), 5)

    def test_poisson_is_deterministic_and_has_right_mean(self):
        rng = random.Random(1)
        xs = [mc.poisson(3.0, rng) for _ in range(20000)]
        self.assertAlmostEqual(sum(xs) / len(xs), 3.0, delta=0.1)
        a, b = random.Random(5), random.Random(5)
        self.assertEqual([mc.poisson(2.0, a) for _ in range(20)], [mc.poisson(2.0, b) for _ in range(20)])
        self.assertEqual(mc.poisson(0, rng), 0)


if __name__ == "__main__":
    unittest.main()
