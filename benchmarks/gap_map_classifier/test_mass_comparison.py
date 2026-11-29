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

    def test_leave_one_out_has_five_entries(self):
        res = mc.analyse(rows(), gnomad(), self.tr, resamples=10)
        self.assertEqual(len(res["D_leave_one_out_top5"]), 5)
        self.assertEqual(res["carried_checked_records"], 6)   # every record except F508del in the synthetic set

    def test_poisson_is_deterministic_and_has_right_mean(self):
        rng = random.Random(1)
        xs = [mc.poisson(3.0, rng) for _ in range(20000)]
        self.assertAlmostEqual(sum(xs) / len(xs), 3.0, delta=0.1)
        a, b = random.Random(5), random.Random(5)
        self.assertEqual([mc.poisson(2.0, a) for _ in range(20)], [mc.poisson(2.0, b) for _ in range(20)])
        self.assertEqual(mc.poisson(0, rng), 0)



class Fixes(unittest.TestCase):
    """Round-1 review findings (cap and verdict, filter, carried over all records, stops)."""

    def setUp(self):
        self.tr = tr()

    def big_unclassified(self, filt="PASS"):
        r = rows()
        g = gnomad() + [gn("9", 0.9, 90000, 100000, extra={"Filters - joint": filt})]
        return r, g

    def test_cap_exceeded_means_no_verdict(self):
        r, g = self.big_unclassified()
        res = mc.analyse(r, g, self.tr, resamples=10)
        self.assertTrue(res["unclassified_cap_exceeded"])
        self.assertTrue(res["reading_rule"]["verdict"].startswith("not interpreted"))

    def test_cap_ignores_non_pass_rows(self):
        r, g = self.big_unclassified(filt="AC0;RF")
        res = mc.analyse(r, g, self.tr, resamples=10)
        self.assertFalse(res["unclassified_cap_exceeded"])          # the only large unclassified row fails the filter
        self.assertEqual(res["non_PASS_joint_filter_rows_joined"], 1)

    def test_cap_not_exceeded_gives_a_verdict(self):
        res = mc.analyse(rows(), gnomad(), self.tr, resamples=10)
        self.assertFalse(res["unclassified_cap_exceeded"])
        self.assertIn(res["reading_rule"]["verdict"], ("within 10 points", "more than 10 points apart")
                      if not res["carried_by_named_alleles"] else ("not interpreted: carried by named alleles",))

    def test_carried_checks_every_record(self):
        # a stub D that flips only when the zero-mass record "z" (never among the top 5 by mass) is removed
        recs = [dict(uid="m%d" % i, band="A", mass=1.0 - i * 0.1) for i in range(8)] + [dict(uid="z", band="A", mass=0.0)]

        def fake(rs, removed):
            return 10.0 if "z" in removed else 20.0
        self.assertTrue(mc.carried_by_single_record(recs, frozenset(), dfn=fake))
        self.assertFalse(mc.carried_by_single_record(recs, frozenset(), dfn=lambda rs, rm: 20.0))
        top5 = {r["uid"] for r in sorted(recs, key=lambda r: -r["mass"])[:5]}
        self.assertNotIn("z", top5)

    def test_d_exactly_15_uses_at_least(self):
        recs = [dict(uid="a%d" % i, band="A", mass=0.0) for i in range(22)] + [dict(uid="a_big", band="A", mass=0.425)] + \
               [dict(uid="c%d" % i, band="C", mass=0.0) for i in range(16)] + [dict(uid="c_big", band="C", mass=0.575)]
        self.assertAlmostEqual(mc.d_value(recs), 15.0, places=9)        # 23 of 40 A by count (57.5) minus 42.5 by mass
        self.assertFalse(mc.carried_by_single_record(recs, frozenset(), dfn=lambda rs, rm: 15.0))   # 15.0 counts as at least 15

    def test_nan_and_inf_stop(self):
        for bad in ("NaN", "inf"):
            g = gnomad()
            g[0]["Allele Frequency"] = bad
            with self.assertRaises(mc.Stop):
                mc.analyse(rows(), g, self.tr, resamples=10)

    def test_no_pass_mass_stops(self):
        g = [gn(x["ClinVar Variation ID"], x["Allele Frequency"], x["Allele Count"], x["Allele Number"],
                extra={"Filters - joint": "AC0;RF"}) for x in gnomad() if x["ClinVar Variation ID"] != "7105"] + [gnomad()[-1]]
        with self.assertRaises(mc.Stop):
            mc.analyse(rows(), g, self.tr, resamples=10)

    def test_missing_column_stops(self):
        g = gnomad()
        for x in g:
            x["Filters - joint "] = x.pop("Filters - joint")      # a trailing space renames the column
        with self.assertRaises(mc.Stop):
            mc.analyse(rows(), g, self.tr, resamples=10)

    def test_af_mismatch_and_an_zero_stop(self):
        g = gnomad()
        g[0]["Allele Frequency"] = "0.5"                          # AC/AN is 1e-5
        with self.assertRaises(mc.Stop):
            mc.analyse(rows(), g, self.tr, resamples=10)
        g = gnomad()
        g[0]["Allele Number"] = "0"
        g[0]["Allele Frequency"] = "1e-5"
        with self.assertRaises(mc.Stop):
            mc.analyse(rows(), g, self.tr, resamples=10)

    def test_blank_af_with_counts_stops(self):
        g = gnomad()
        g[0]["Allele Frequency"] = ""
        g[0]["Allele Count"] = "500"
        with self.assertRaises(mc.Stop):
            mc.analyse(rows(), g, self.tr, resamples=10)

    def test_missing_f508del_stops(self):
        r = [x for x in rows() if x["uid"] != "7105"]
        g = [x for x in gnomad() if x["ClinVar Variation ID"] != "7105"]
        with self.assertRaises(mc.Stop):
            mc.analyse(r, g, self.tr, resamples=10)

    def test_zero_mass_stops(self):
        g = [gn("1", 0, 0, 100000), gn("2", 0, 0, 100000), gn("7105", 0.7, 70000, 100000)]
        with self.assertRaises(mc.Stop):
            mc.analyse(rows(), g, self.tr, resamples=10)

    def test_integrity_matches_fetched_not_only_included(self):
        # a P/LP-tagged gnomAD row whose record was fetched but excluded must still count as matched
        g = gnomad() + [gn("555", 1e-5, 1, 100000)]
        res = mc.analyse(rows(), g, self.tr, resamples=10, fetched={r["uid"] for r in rows()} | {"555"})
        self.assertEqual(res["match_rate"], 1.0)

    def test_af_column_consistency_reported(self):
        res = mc.analyse(rows(), gnomad(), self.tr, resamples=10)
        self.assertLess(res["AF_column_vs_AC_over_AN_max_abs_diff"], 1e-9)
        if PLANTED:
            self.assertGreater(res["AF_column_vs_AC_over_AN_max_abs_diff"], 1.0)

    def test_poisson_normal_branch_mean(self):
        rng = random.Random(3)
        xs = [mc.poisson(100.0, rng) for _ in range(20000)]
        self.assertAlmostEqual(sum(xs) / len(xs), 100.0, delta=0.5)


if __name__ == "__main__":
    unittest.main()
