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
    ("c.621+1G>T", ["splice donor variant"], "A", "canonical donor"),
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
        band, why = bc.classify(tr, "c.53-100_164+100del", ["frameshift variant"])
        self.assertEqual((band, why.split(" (")[0]), ("B", "whole-exon deletion"))
        # exons 2 and 3 (124..343): 111 + 109 = 220 coding nt, not divisible by 3: A
        band, _ = bc.classify(tr, "c.53-100_273+100del", ["inframe deletion"])
        self.assertEqual(band, "A")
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

    def test_bad_transcript_stops(self):
        bad = bc.Transcript(71, 4513, self.tr.exons[:-1])
        self.assertTrue(bad.check_parity())


if __name__ == "__main__":
    unittest.main()
