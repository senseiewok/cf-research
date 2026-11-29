"""Controls for band_classifier.py (standard library only).

Run: python test_band_classifier.py
     python test_band_classifier.py --planted-defect   (must exit non-zero)
"""
import os
import sys
import unittest

import band_classifier as bc

HERE = os.path.dirname(os.path.abspath(__file__))
PLANTED = "--planted-defect" in sys.argv
if PLANTED:
    sys.argv.remove("--planted-defect")


def transcript():
    with open(os.path.join(HERE, "fixtures", "NM_000492.4.gb"), encoding="utf8") as f:
        return bc.Transcript(*bc.parse_genbank_exons(f.read()))


# (cdna change, consequence terms, expected band, label)
CONTROLS = [
    ("c.3846G>A", ["nonsense"], "A", "W1282X"),
    ("c.1624G>T", ["nonsense"], "A", "G542X"),
    ("c.1657C>T", ["nonsense"], "A", "R553X"),
    ("c.4192C>T", ["nonsense"], "A", "nonsense just outside the window"),
    ("c.4193C>T", ["nonsense"], "B", "nonsense at window start"),
    ("c.4300C>T", ["nonsense"], "B", "nonsense in last exon"),
    ("c.4200del", ["frameshift variant"], "B", "frameshift in window"),
    ("c.1521del", ["frameshift variant"], "A", "frameshift early"),
    ("c.489+1G>T", ["splice donor variant"], "A", "canonical donor"),
    ("c.1585-1G>A", ["splice acceptor variant"], "A", "canonical acceptor"),
    ("c.2657+5G>A", ["intron variant"], "B", "+5 splice region"),
    ("c.3849+4000C>T", ["intron variant"], "unclassified", "deep intronic"),
    ("c.1521_1523del", ["inframe deletion"], "C", "F508del"),
    ("c.1519_1521del", ["inframe deletion"], "C", "I507del"),
    ("c.1652G>A", ["missense variant"], "C", "G551D"),
    ("c.1652G>A", ["missense variant", "nonsense"], "unclassified", "two bands in one record"),
    ("c.1652G>A", ["missense variant", "3 prime UTR variant"], "C", "unmapped term ignored"),
    ("c.1652G>A", ["3 prime UTR variant"], "unclassified", "no mapped term"),
    ("c.1652G>?", ["missense variant"], "unclassified", "unparsable"),
    ("c.-5_10del", ["frameshift variant"], "unclassified", "start in 5' UTR: no position rule"),
    ("c.*20_*25del", ["frameshift variant"], "B", "start in 3' UTR"),
    ("c.1652_1653delinsAT", ["inframe indel"], "C", "delins is not a plain deletion"),
]

if PLANTED:  # one control's expectation is moved; the suite must fail
    CONTROLS[0] = ("c.3846G>A", ["nonsense"], "C", "PLANTED wrong expected band")


class Controls(unittest.TestCase):
    def setUp(self):
        self.tr = transcript()

    def test_transcript_parity(self):
        self.assertEqual(self.tr.check_parity(), [])
        self.assertEqual(self.tr.last_junction_c, 4242)
        self.assertEqual(self.tr.window_start_c, 4193)

    def test_control_table(self):
        for cdna, terms, want, label in CONTROLS:
            band, _ = bc.classify(self.tr, cdna, terms)
            self.assertEqual(band, want, "%s %s" % (label, cdna))

    def test_whole_exon_deletions(self):
        tr = self.tr
        # exon 2 is transcript 124..234 -> c.54..c.164 (111 nt, divisible by 3): B
        band, why = bc.classify(tr, "c.53-100_164+100del", ["inframe deletion"])
        self.assertEqual((band, why.startswith("term+whole-exon deletion")), ("B", True))
        # frozen order: a splice term (A) wins over an in-frame whole-exon deletion (B)
        band, _ = bc.classify(tr, "c.53-100_164+100del", ["splice acceptor variant", "splice donor variant"])
        self.assertEqual(band, "A")
        # exons 2 and 3 (124..343): 111 + 109 = 220 coding nt, not divisible by 3: A
        band, _ = bc.classify(tr, "c.53-100_273+100del", ["inframe deletion"])
        self.assertEqual(band, "A")
        # uncertain-endpoint notation: exons 18-20 (c.2989..c.3468) = 151+228+101 = 480 nt: B
        band, why = bc.classify(tr, "c.(2988+1_2989-1)_(3468+1_3469-1)del", [])
        self.assertEqual((band, why), ("B", "whole-exon deletion (3 exons, 480 coding nt)"))
        # delins must not be read as a plain deletion
        self.assertEqual(bc.parse_change(tr, "c.53-100_164+100delins")["kind"], "delins")
        # exonic endpoint: not a whole-exon rule, falls to terms
        band, why = bc.classify(tr, "c.60_273+100del", ["inframe deletion"])
        self.assertEqual((band, why), ("C", "term"))

    def test_window_flag(self):
        self.assertTrue(bc.in_window(self.tr, "c.4200C>T"))
        self.assertFalse(bc.in_window(self.tr, "c.4192C>T"))
        self.assertFalse(bc.in_window(self.tr, "c.4200+5C>T"))

    def test_synthetic_table_counts(self):
        rows = [("c.3846G>A", ["nonsense"])] * 3 + [("c.4300C>T", ["nonsense"])] * 2 + \
               [("c.1652G>A", ["missense variant"])] * 4 + [("c.3849+4000C>T", ["intron variant"])]
        counts = {}
        for cdna, terms in rows:
            b, _ = bc.classify(self.tr, cdna, terms)
            counts[b] = counts.get(b, 0) + 1
        self.assertEqual(counts, {"A": 3, "B": 2, "C": 4, "unclassified": 1})

    def test_boundary_check(self):
        tr = self.tr
        self.assertTrue(bc.boundary_check(tr, "c.489+1G>T"))      # exon 4 ends at c.489
        self.assertTrue(bc.boundary_check(tr, "c.1585-1G>A"))     # exon 11 starts at c.1585
        self.assertFalse(bc.boundary_check(tr, "c.490+1G>T"))     # planted: one base off must fail
        self.assertIsNone(bc.boundary_check(tr, "c.1652G>A"))

    def test_inclusion_modes(self):
        f508 = {"title": "NM_000492.3(CFTR):c.1521_1523del (p.Phe508del)", "obj_type": "Deletion",
                "variation_set": [{"cdna_change": "c.1521_1523del"}],
                "germline_classification": {"description": "Pathogenic", "review_status": "practice guideline"}}
        empty = {"title": "NM_000492.4(CFTR):c.1585-1G>A", "obj_type": "single nucleotide variant",
                 "variation_set": [{"cdna_change": ""}],
                 "germline_classification": {"description": "Likely pathogenic",
                                             "review_status": "criteria provided, single submitter"}}
        self.assertEqual(bc.include(f508, "v1")[0], "")            # run 1 defect, kept reproducible
        self.assertEqual(bc.include(f508, "v2")[0], "c.1521_1523del")
        self.assertEqual(bc.include(empty, "v1")[0], "")
        self.assertEqual(bc.include(empty, "v2")[0], "c.1585-1G>A")
        conflicting = dict(empty, germline_classification={"description": "Conflicting classifications of pathogenicity"})
        self.assertEqual(bc.include(conflicting, "v2")[0], "")
        micro = dict(f508, obj_type="Microsatellite")
        self.assertIn("object type", bc.include(micro, "v2")[1])

    def test_review_allow_list(self):
        def rec(s):
            return {"germline_classification": {"review_status": s}}
        self.assertTrue(bc.reviewed(rec("reviewed by expert panel")))
        self.assertTrue(bc.reviewed(rec("practice guideline")))
        self.assertTrue(bc.reviewed(rec("criteria provided, single submitter")))
        self.assertFalse(bc.reviewed(rec("no assertion criteria provided")))
        self.assertFalse(bc.reviewed(rec("criteria provided, conflicting classifications")))

    def test_tally_function(self):
        rows = [{"band": "A", "why": "term"}] * 2 + [{"band": "unclassified", "why": "multi-term"}]
        t = bc.tally(rows)
        self.assertEqual((t["A"], t["unclassified"], t["total"]), (2, 1, 3))
        self.assertEqual(t["unclassified_by_reason"], {"multi-term": 1})

    def test_bad_transcript_stops(self):
        bad = bc.Transcript(71, 4513, self.tr.exons[:-1])
        self.assertTrue(bad.check_parity())


if __name__ == "__main__":
    unittest.main()
