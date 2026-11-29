"""Synthetic controls for count_look.py (standard library only).
Run: python test_count_look.py ; python test_count_look.py --planted-defect (must exit non-zero)."""
import sys
import unittest
import unittest.mock

import count_look as cl

PLANTED = "--planted-defect" in sys.argv
if PLANTED:
    sys.argv.remove("--planted-defect")


def act(i, assay, comp, val, doc="CHEMBL_D1", desc="CFTR potentiator", rel="=", parent=None, dup=0, typ="EC50"):
    return {"activity_id": i, "assay_chembl_id": assay, "molecule_chembl_id": comp, "parent_molecule_chembl_id": parent or comp,
            "pchembl_value": None if val is None else str(val), "standard_relation": rel, "standard_type": typ,
            "document_chembl_id": doc, "assay_description": desc, "assay_type": "F", "assay_variant_mutation": None,
            "potential_duplicate": dup, "data_validity_comment": None}


def assay_rows(assay, n, lo, hi, doc="CHEMBL_D1", desc="CFTR potentiator", start=0, **kw):
    """n distinct compounds spread evenly between lo and hi."""
    step = (hi - lo) / (n - 1) if n > 1 else 0
    return [act(start + i, assay, "C_%s_%d" % (assay, i), round(lo + i * step, 4), doc, desc, **kw) for i in range(n)]


class T(unittest.TestCase):
    def test_threshold_edges(self):
        rows = assay_rows("A19", 19, 5.0, 7.0) + assay_rows("A20", 20, 5.0, 7.0, start=100) + \
               assay_rows("R099", 20, 5.0, 5.99, start=200) + assay_rows("R100", 20, 5.0, 6.0, start=300)
        agg = cl.aggregate(rows)
        q = {a["assay"]: a["nodup"]["qualifies"] for a in agg["assays"]}
        self.assertEqual(q, {"A19": False, "A20": True, "R099": False, "R100": not PLANTED and True or False})

    def test_repeat_and_salt_counted_once_and_median(self):
        rows = assay_rows("X", 20, 5.0, 7.0)
        rows.append(act(500, "X", "C_X_0", 9.0))                         # repeat of compound 0 in the same assay
        rows.append(act(502, "X", "C_X_0", 6.0))                         # three values 5.0, 9.0, 6.0: median 6.0, mean 6.67
        rows.append(act(501, "X", "SALT_OF_1", 6.0, parent="C_X_1"))     # salt form shares the parent
        agg = cl.aggregate(rows)
        a = agg["assays"][0]
        self.assertEqual(a["all"]["compounds"], 20)
        # compound 0 becomes median(5.0, 9.0) = 7.0, so the range is 7.0 - the next lowest median (5.1052..), not 9.0 - 5.0
        self.assertLess(a["all"]["range"], 2.0)

    def test_filters_drop_censored_and_null(self):
        rows = assay_rows("F", 20, 5.0, 7.0)
        rows += [act(600, "F", "Q1", 4.0, rel="<"), act(601, "F", "Q2", None)]
        agg = cl.aggregate(rows)
        self.assertEqual(agg["filtered_activities"], 20)
        self.assertEqual(agg["assays"][0]["all"]["compounds"], 20)
        self.assertEqual(agg["total_activities"], 22)

    def test_duplicates_removed_before_qualifying(self):
        rows = assay_rows("D", 20, 5.0, 7.0)
        for r in rows[:5]:
            r["potential_duplicate"] = 1
        agg = cl.aggregate(rows)
        a = agg["assays"][0]
        self.assertTrue(a["all"]["qualifies"])
        self.assertFalse(a["nodup"]["qualifies"])
        self.assertEqual(agg["potential_duplicate_rows"], 5)

    def test_tags(self):
        cases = {"Potentiation of F508del-CFTR": "potentiator", "temperature-rescued F508del CFTR": "potentiator",
                 "Corrected for background activity": "other", "Corrector activity in CFBE cells": "corrector",
                 "Rescue of trafficking": "corrector", "potentiator rescue assay": "potentiator", None: "no description",
                 "  ": "no description", "Inhibition of CFTR chloride current": "inhibitor", "Activity at CFTR": "other",
                 "GATING of channel": "potentiator"}
        for desc, want in cases.items():
            self.assertEqual(cl.tag_stratum(desc), want, desc)

    def test_feasibility_counts_publications_only(self):
        rows = []
        docs = {}
        for i in range(12):
            d = "DOC%d" % i
            rows += assay_rows("A%d" % i, 20, 5.0, 7.0, doc=d, start=i * 100)
            docs[d] = {"doc_type": "PUBLICATION" if i < 9 else "PATENT", "authors": "Author%d, B" % (i % 4)}
        agg = cl.aggregate(rows)
        strata, best, verdict = cl.feasibility(agg, docs)
        self.assertEqual(strata["potentiator"]["qualifying_publication_documents"], 9)
        self.assertEqual(strata["potentiator"]["qualifying_non_publication_documents"], 3)
        self.assertEqual(strata["potentiator"]["distinct_first_authors"], 4)
        self.assertEqual(verdict, "borderline")
        docs["DOC9"]["doc_type"] = "PUBLICATION"
        _, best, verdict = cl.feasibility(agg, docs)
        self.assertEqual(verdict, "enough data to proceed to a pre-registered test")

    def test_inhibitor_stratum_cannot_satisfy_the_reading(self):
        rows, docs = [], {}
        for i in range(12):
            d = "DOC%d" % i
            rows += assay_rows("A%d" % i, 20, 5.0, 7.0, doc=d, desc="Inhibition of CFTR", start=i * 100)
            docs[d] = {"doc_type": "PUBLICATION", "authors": "X, Y"}
        strata, best, verdict = cl.feasibility(cl.aggregate(rows), docs)
        self.assertEqual(strata["inhibitor"]["qualifying_publication_documents"], 12)
        self.assertEqual(verdict, "could not test")

    def test_paging_completeness(self):
        def page(rows, total, nxt=None):
            return {"page_meta": {"total_count": total, "next": nxt}, "activities": rows}
        pages = {"p1": page([{"activity_id": 1}, {"activity_id": 2}], 4, "/next2"), "p2": page([{"activity_id": 3}, {"activity_id": 4}], 4)}

        def fetch(url):
            return pages["p2"] if url.endswith("/next2") else pages["p1"]
        self.assertEqual(len(cl.read_activities(fetch)), 4)
        pages["p2"] = page([{"activity_id": 3}, {"activity_id": 2}], 4)       # duplicated id
        with self.assertRaises(cl.Incomplete):
            cl.read_activities(fetch)
        pages["p2"] = page([{"activity_id": 3}], 4)                           # a row short
        with self.assertRaises(cl.Incomplete):
            cl.read_activities(fetch)

    def test_target_check(self):
        cl.check_target({"pref_name": cl.TARGET_NAME, "organism": "Homo sapiens"})
        with self.assertRaises(cl.Incomplete):
            cl.check_target({"pref_name": "Something else", "organism": "Homo sapiens"})
        with self.assertRaises(cl.Incomplete):
            cl.check_target({"pref_name": cl.TARGET_NAME, "organism": "Mus musculus"})

    def test_median_not_mean_per_compound(self):
        # 19 compounds at 6.0 and one compound with values 5.0, 5.0, 9.0: median 5.0 (mean 6.33).
        rows = [act(i, "M", "C%d" % i, 6.0) for i in range(19)]
        rows += [act(100, "M", "ODD", 5.0), act(101, "M", "ODD", 5.0), act(102, "M", "ODD", 9.0)]
        a = cl.aggregate(rows)["assays"][0]
        self.assertEqual(a["all"]["compounds"], 20)
        self.assertAlmostEqual(a["all"]["range"], 1.0, places=6)               # a mean would give 0.333
        self.assertTrue(a["all"]["qualifies"])

    def test_float_boundary_at_exactly_one(self):
        # 3.1 to 4.1 is 0.9999999999999996 in floating point; the rule says at least 1.0
        agg = cl.aggregate(assay_rows("FB", 20, 3.1, 4.1))
        self.assertTrue(agg["assays"][0]["nodup"]["qualifies"])

    def test_verdict_boundaries_four_five_nine_ten(self):
        def verdict_for(n_docs):
            rows, docs = [], {}
            for i in range(n_docs):
                d = "DOC%d" % i
                rows += assay_rows("A%d" % i, 20, 5.0, 7.0, doc=d, start=i * 100)
                docs[d] = {"doc_type": "PUBLICATION", "authors": "A%d, B" % i}
            return cl.feasibility(cl.aggregate(rows), docs)[2]
        self.assertEqual(verdict_for(4), "could not test")
        self.assertEqual(verdict_for(5), "borderline")
        self.assertEqual(verdict_for(9), "borderline")
        self.assertEqual(verdict_for(10), "enough data to proceed to a pre-registered test")

    def test_document_read_must_return_every_id(self):
        def fetch(url):
            return {"documents": [{"document_chembl_id": "D1", "doc_type": "PUBLICATION"}]}
        self.assertEqual(set(cl.read_documents(fetch, ["D1"])), {"D1"})
        with self.assertRaises(cl.Incomplete):
            cl.read_documents(fetch, ["D1", "D2"])

    def test_client_retries_three_times_then_incomplete(self):
        calls = []

        def boom(req, timeout=0):
            calls.append(1)
            raise OSError("network down")
        c = cl.Client()
        with unittest.mock.patch("urllib.request.urlopen", boom), unittest.mock.patch("time.sleep"):
            with self.assertRaises(cl.Incomplete):
                c.get("https://example.invalid/x")
        self.assertEqual(len(calls), 4)                                      # one try and three retries

    def test_failed_runs_give_no_reading(self):
        def inc(url):
            raise cl.Incomplete("stopped")
        self.assertEqual(cl.run_look(inc)["status"], "incomplete")

        def bad(url):
            return {"unexpected": True}                                     # a reply with no page_meta, no pref_name
        r = cl.run_look(bad)
        self.assertEqual(r["status"], "incomplete")
        self.assertNotIn("reading", r)

    def test_parent_fallback_counted(self):
        rows = assay_rows("P", 20, 5.0, 7.0)
        rows[0]["parent_molecule_chembl_id"] = None
        self.assertEqual(cl.aggregate(rows)["parent_missing_fallbacks"], 1)

    def test_spread(self):
        rng, iqr = cl.spread([1.0, 2.0, 3.0, 4.0, 5.0])
        self.assertEqual(rng, 4.0)
        self.assertAlmostEqual(iqr, 2.0)


if __name__ == "__main__":
    unittest.main()
