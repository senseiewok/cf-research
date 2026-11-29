"""Synthetic controls for core.py (standard library; the numpy audit is skipped if numpy is absent).
Run: python test_core.py ; python test_core.py --planted-defect (must exit non-zero)."""
import math
import random
import sys
import unittest

import core

PLANTED = "--planted-defect" in sys.argv
if PLANTED:
    sys.argv.remove("--planted-defect")


def act(assay, doc, smiles, p, desc="CFTR potentiator", rel="=", dup=0):
    return {"assay_chembl_id": assay, "document_chembl_id": doc, "canonical_smiles": smiles, "pchembl_value": p,
            "standard_relation": rel, "potential_duplicate": dup, "assay_description": desc}


def synthetic_world(n_docs=12, per=24, signal="counts", noise=0.15, seed=1, leak=False):
    """Documents of one assay each. Potency is a shared linear function of features (signal) plus noise."""
    rng = random.Random(seed)
    nc, nd = 8, 3
    w_counts = [rng.gauss(0, 1) for _ in range(nc)]
    w_desc = [rng.gauss(0, 1) for _ in range(nd)]
    feats, acts, doc_type, authors = {}, [], {}, {}
    uid = 0
    for d in range(n_docs):
        doc = "D%d" % d
        doc_type[doc] = "PUBLICATION"
        authors[doc] = "AUTHOR%d" % d
        for i in range(per):
            uid += 1
            counts = [float(rng.randint(0, 3)) for _ in range(nc)]
            desc = [rng.gauss(0, 1) for _ in range(nd)]
            bits = sum(1 << b for b in range(2048) if rng.random() < 0.02)
            smi = "S%d" % uid
            feats[smi] = {"bits": bits, "counts": counts, "desc": desc}
            if signal == "counts":
                true = sum(a * b for a, b in zip(w_counts, counts))
            elif signal == "desc":
                true = sum(a * b for a, b in zip(w_desc, desc))
            else:
                true = 0.0
            p = 6.0 + true + rng.gauss(0, noise if signal != "none" else 1.5)
            if signal == "none":
                p = 6.0 + rng.gauss(0, 1.5)
            acts.append(act("A%d" % d, doc, smi, p))
    return acts, {s: s for s in feats}, feats, doc_type, authors


class Pipeline(unittest.TestCase):
    def test_tag_rules(self):
        self.assertEqual(core.tag_stratum("Potentiation of CFTR"), "potentiator")
        self.assertEqual(core.tag_stratum("temperature-rescued F508del"), "potentiator")
        self.assertEqual(core.tag_stratum("Corrected for background"), "other")
        self.assertEqual(core.tag_stratum("Inhibition of CFTR current"), "inhibitor")
        self.assertEqual(core.tag_stratum(None), "no description")

    def test_filters_thresholds_and_references(self):
        acts = []
        for i in range(19):
            acts.append(act("A19", "D1", "s%d" % i, 5 + i * 0.1))
        for i in range(20):
            acts.append(act("A20", "D2", "t%d" % i, 5 + i * 0.1))                 # range 1.9, 20 compounds: qualifies
        for i in range(20):
            acts.append(act("R", "D3", "u%d" % i, 5 + i * 0.049))                 # range 0.931: fails
        acts.append(act("A20", "D2", "cens", 9.0, rel="<"))                       # censored: dropped
        acts.append(act("A20", "D2", "dup", 9.0, dup=1))                          # duplicate: dropped
        acts.append(act("INH", "D4", "v0", 5.0, desc="Inhibition of CFTR"))       # inhibitor assay excluded
        comp = {a["canonical_smiles"]: a["canonical_smiles"] for a in acts}
        t = core.build_tables(acts, comp, {"D1": "PUBLICATION", "D2": "PUBLICATION", "D3": "PUBLICATION", "D4": "PUBLICATION"})
        self.assertEqual(set(t["qualifying"]), {"A20"})
        self.assertEqual(t["counts"]["inhibitor_assays_excluded"], 1)
        # a compound in 4 documents is a reference compound and is removed everywhere
        acts2 = [act("X%d" % d, "D%d" % d, "REF", 6.0) for d in range(4)] + [act("X0", "D0", "other", 6.5)]
        comp2 = {"REF": "REF", "other": "other"}
        t2 = core.build_tables(acts2, comp2, {"D%d" % d: "PUBLICATION" for d in range(4)})
        self.assertEqual(t2["counts"]["reference_compounds_removed"], 1)
        self.assertNotIn("REF", t2["assay_med"].get("X0", {}))

    def test_publication_only_units(self):
        acts = [act("P", "PAT", "c%d" % i, 5 + i * 0.1) for i in range(20)]
        comp = {a["canonical_smiles"]: a["canonical_smiles"] for a in acts}
        t = core.build_tables(acts, comp, {"PAT": "PATENT"})
        self.assertEqual(t["unit_docs"], [])

    def test_cluster_edge_rules_exact(self):
        # shared 5 compounds but less than half of the smaller document: no edge
        acts = [act("a", "D1", "c%d" % i, 5 + i * 0.1) for i in range(20)] + [act("b", "D2", "c%d" % i, 5 + i * 0.1) for i in range(15, 35)]
        comp = {a["canonical_smiles"]: a["canonical_smiles"] for a in acts}
        t = core.build_tables(acts, comp, {"D1": "PUBLICATION", "D2": "PUBLICATION"})
        self.assertEqual(len(core.clusters_of(t, {})), 2)
        # 10 shared of 20: 2 x shared >= 20: edge
        acts = [act("a", "D1", "c%d" % i, 5 + i * 0.1) for i in range(20)] + [act("b", "D2", "c%d" % i, 5 + i * 0.1) for i in range(10, 30)]
        comp = {a["canonical_smiles"]: a["canonical_smiles"] for a in acts}
        t = core.build_tables(acts, comp, {"D1": "PUBLICATION", "D2": "PUBLICATION"})
        self.assertEqual(len(core.clusters_of(t, {})), 1)
        # same author and one shared compound: edge; same author and none shared: no edge
        acts = [act("a", "D1", "c%d" % i, 5 + i * 0.1) for i in range(20)] + [act("b", "D2", "c%d" % i, 5 + i * 0.1) for i in range(19, 39)]
        comp = {a["canonical_smiles"]: a["canonical_smiles"] for a in acts}
        t = core.build_tables(acts, comp, {"D1": "PUBLICATION", "D2": "PUBLICATION"})
        self.assertEqual(len(core.clusters_of(t, {"D1": "LI Y", "D2": "LI Y"})), 1)
        self.assertEqual(len(core.clusters_of(t, {"D1": "LI Y", "D2": "WANG X"})), 2)
        self.assertEqual(len(core.clusters_of(t, {})), 2)

    def test_independence_void_rules(self):
        t = {"qualifying": {"a%d" % i: True for i in range(20)}, "assay_doc": {"a%d" % i: "D%d" % (i // 2) for i in range(20)}}
        ten = [["D%d" % i] for i in range(10)]
        self.assertFalse(core.independence(t, ten)["void"])
        self.assertTrue(core.independence(t, ten[:9])["void"])                       # fewer than 10 clusters
        big = [["D0", "D1", "D2", "D3", "D4"]] + [["D%d" % i] for i in range(5, 10)] + [["X%d" % i] for i in range(4)]
        self.assertTrue(core.independence(t, big)["void"])                           # one cluster holds more than 40%


class Statistics(unittest.TestCase):
    def test_spearman_ties_and_constants(self):
        self.assertAlmostEqual(core.spearman([1, 2, 3, 4], [10, 20, 30, 40]), 1.0)
        self.assertAlmostEqual(core.spearman([1, 2, 3, 4], [40, 30, 20, 10]), -1.0)
        self.assertEqual(core.spearman([5, 5, 5], [1, 2, 3]), 0.0)
        self.assertEqual(core.spearman([1.0, 1.0 + 1e-12, 1.0], [1, 2, 3]), 0.0)    # near-constant within tolerance
        self.assertEqual(core.ranks([3, 1, 3, 2]), [3.5, 1.0, 3.5, 2.0])

    def test_cluster_weights_n_minus_3(self):
        s = [(23, 0.9, 0.1, 0.1), (13, 0.2, 0.2, 0.2)]                              # weights 20 and 10
        self.assertAlmostEqual(core.cluster_diff(s, "A"), (20 * 0.8 + 10 * 0.0) / 30)

    def test_sign_flip_known_value(self):
        # three differences 0.3, 0.3, 0.3 with shift 0.05: only the all-positive pattern ties the observed sum: p = 1/8
        self.assertAlmostEqual(core.sign_flip_p([0.3, 0.3, 0.3]), 1 / 8)
        self.assertGreater(core.sign_flip_p([0.05, 0.05, 0.05, 0.05]), 0.5)
        if PLANTED:
            self.assertAlmostEqual(core.sign_flip_p([0.3, 0.3, 0.3]), 1 / 4)

    def test_wilcoxon_known_value(self):
        # all of 4 shifted differences positive: exact one-sided p = 1/16
        self.assertAlmostEqual(core.wilcoxon_p([0.3, 0.4, 0.5, 0.6]), 1 / 16)

    def test_outcome_rule_cases(self):
        up = [0.2] * 10
        flat = [0.0] * 10
        down = [-0.2] * 10
        self.assertEqual(core.outcome_rule({"A": up, "B": up})[0], "directional gain")
        self.assertEqual(core.outcome_rule({"A": up, "B": flat})[0], "no clear difference")
        self.assertEqual(core.outcome_rule({"A": up, "B": down})[0], "no clear difference (detectably worse than baseline B)")
        self.assertEqual(core.outcome_rule({"A": down, "B": down})[0], "detectably worse than both baselines")
        mixed = [0.2] * 7 + [0.0] * 3                                              # mean 0.14 but only 70% above the margin
        self.assertEqual(core.outcome_rule({"A": mixed, "B": mixed})[0], "no clear difference")
        low = [0.1] * 10                                                           # all clusters above the margin but mean below 0.12
        self.assertEqual(core.outcome_rule({"A": low, "B": low})[0], "no clear difference")

    def test_bootstrap_interval_brackets_the_mean(self):
        ds = [0.1, 0.2, 0.15, 0.05, 0.3, 0.12, 0.18, 0.22]
        lo, hi = core.bootstrap_interval(ds, resamples=2000)
        self.assertLess(lo, sum(ds) / len(ds))
        self.assertGreater(hi, sum(ds) / len(ds))


class Models(unittest.TestCase):
    def test_cholesky_matches_direct_solution(self):
        A = [[4.0, 1.0, 0.5], [1.0, 3.0, 0.2], [0.5, 0.2, 2.0]]
        b = [1.0, 2.0, 3.0]
        x = core.cholesky_solve(A, b)
        for i in range(3):
            self.assertAlmostEqual(sum(A[i][j] * x[j] for j in range(3)), b[i], places=9)

    def test_independent_audit_numpy_vs_stdlib(self):
        try:
            import numpy  # noqa: F401
        except ImportError:
            self.skipTest("numpy not installed")
        rng = random.Random(3)
        X = [[rng.gauss(0, 1) for _ in range(6)] for _ in range(80)]
        y = [sum(r[:3]) + rng.gauss(0, 0.1) for r in X]
        Xs, _ = core.standardise(X, [])
        m1 = core.ridge_fit(Xs, y, 1.0, core.cholesky_solve)
        m2 = core.ridge_fit(Xs, y, 1.0, core.make_solver(True))
        for a, b in zip(m1[0], m2[0]):
            self.assertAlmostEqual(a, b, places=6)

    def test_ridge_recovers_a_linear_signal(self):
        rng = random.Random(5)
        X = [[rng.gauss(0, 1) for _ in range(4)] for _ in range(200)]
        y = [2 * r[0] - r[1] + rng.gauss(0, 0.05) for r in X]
        Xs, (Xt,) = core.standardise(X, [X[:5]])
        m = core.ridge_fit(Xs, y, 0.01, core.cholesky_solve)
        for p, t in zip(core.ridge_predict(m, Xt), y[:5]):
            self.assertAlmostEqual(p, t, delta=0.3)

    def test_alpha_choice_ties_go_to_larger(self):
        rng = random.Random(9)
        X = [[rng.gauss(0, 1)] for _ in range(60)]
        y = [rng.gauss(0, 1) for _ in range(60)]
        groups = [i % 6 for i in range(60)]
        import unittest.mock as mock
        # with an identical error at every alpha the tie goes to the largest alpha
        with mock.patch.object(core, "ridge_predict", lambda m, X: [0.0] * len(X)):
            self.assertEqual(core.choose_alpha(X, y, groups, core.cholesky_solve), core.ALPHAS[-1])
        self.assertEqual(core.choose_alpha(X[:1], y[:1], [0], core.cholesky_solve), core.ALPHAS[-1])    # fewer than 2 groups

    def test_tanimoto(self):
        self.assertEqual(core.tanimoto(0b1100, 0b0110), 1 / 3)
        self.assertEqual(core.tanimoto(0, 0), 0.0)


def run_world(signal, seed=1, **kw):
    acts, comp, feats, dtype, authors = synthetic_world(signal=signal, seed=seed, **kw)
    t = core.build_tables(acts, comp, dtype)
    cl = core.clusters_of(t, {})
    return t, feats, cl


class EndToEnd(unittest.TestCase):
    def test_planted_structure_signal_gives_a_directional_gain(self):
        t, feats, cl = run_world("counts")
        self.assertEqual(len(cl), 12)
        res = core.benchmark(t, feats, cl, thr=0.6, solve=core.make_solver(True))
        label, detail = core.outcome_rule(res["cdiff"])
        self.assertEqual(res["excluded_clusters"], 0)
        self.assertEqual(label, "directional gain", detail)

    def test_descriptor_only_signal_is_not_a_gain_over_baseline_B(self):
        t, feats, cl = run_world("desc")
        res = core.benchmark(t, feats, cl, thr=0.6, solve=core.make_solver(True))
        label, detail = core.outcome_rule(res["cdiff"])
        self.assertTrue(label.startswith("no clear difference"), (label, detail))   # B learns the same signal: no gain over B

    def test_null_data_gives_no_clear_difference_and_the_controls_pass(self):
        t, feats, cl = run_world("none")
        res = core.benchmark(t, feats, cl, thr=0.6, solve=core.make_solver(True))
        label, _ = core.outcome_rule(res["cdiff"])
        self.assertEqual(label, "no clear difference")
        ctl = core.held_out_shuffle_control(res, replicates=150)
        self.assertTrue(core.control_passes(ctl), ctl)

    def test_identical_compound_in_training_is_always_dropped(self):
        t, feats, cl = run_world("none", per=24)
        # plant a leak: a held-out compound appears, with its true potency, in another document's assay
        victim_doc = cl[0][0]
        a_victim = next(a for a in t["qualifying"] if t["assay_doc"][a] == victim_doc)
        smi = sorted(t["assay_med"][a_victim])[0]
        other = next(a for a in t["assay_med"] if t["assay_doc"][a] != victim_doc)
        t["assay_med"][other][smi] = t["assay_med"][a_victim][smi]
        fold = core.run_fold(dict(t, doc_cluster={}), feats, set(cl[0]), None, core.make_solver(True))
        self.assertGreaterEqual(fold["identical_dropped"], 1)                        # dropped even with no Tanimoto threshold
        if PLANTED:
            self.assertEqual(fold["identical_dropped"], 0)

    def test_training_label_shuffle_control_kills_the_signal(self):
        t, feats, cl = run_world("counts")
        tt = dict(t, doc_cluster={d: "C%d" % i for i, c in enumerate(cl) for d in c})
        f = core.run_fold(tt, feats, set(cl[0]), 0.6, core.make_solver(True), fixed_alpha={"full": 1.0, "B": 1.0})
        base = core.score_fold(f, t)[0][1]
        shuffled = core.shuffled_refit(f, random.Random(2), core.make_solver(True))
        s = core.score_fold(shuffled, t)
        self.assertGreater(base, 0.8)                                                 # the real model ranks the held-out assay
        self.assertLess(s[0][1], 0.6)                                                 # shuffled training labels destroy it

    def test_zero_score_counter(self):
        fold = {"assays": {"x": ["a", "b", "c"]}, "preds": {"full": {"a": 1.0, "b": 1.0, "c": 1.0}, "A": {"a": 1, "b": 2, "c": 3}, "B": {"a": 3, "b": 2, "c": 1}}}
        self.assertEqual(core.count_zero_scores([fold]), {"full": 1, "A": 0, "B": 0})

    def test_small_fold_is_excluded_not_run(self):
        t, feats, cl = run_world("counts", n_docs=3, per=24)                         # each fold trains on only 48 rows (< 50)
        fold = core.run_fold(dict(t, doc_cluster={}), feats, set(cl[0]), None, core.make_solver(True))
        self.assertTrue(fold["excluded"])
        res = core.benchmark(t, feats, cl, thr=None, solve=core.make_solver(True))
        self.assertEqual(res["excluded_clusters"], len(cl))
        self.assertEqual(res["folds"], [])


class Runner(unittest.TestCase):
    def test_first_author_key(self):
        import run_benchmark as rb
        self.assertEqual(rb.first_author_key("Smith J, Doe A"), "SMITH J")
        self.assertEqual(rb.first_author_key("li Y.,Wang X"), "LI Y")
        self.assertEqual(rb.first_author_key("Cher"), "CHER")
        self.assertIsNone(rb.first_author_key(None))
        self.assertIsNone(rb.first_author_key(""))

    def test_one_run_end_to_end_and_void_on_few_clusters(self):
        import run_benchmark as rb
        acts, comp, feats, dtype, authors = synthetic_world(signal="counts", seed=1)
        out, res, tables = rb.one_run(acts, {}, comp, feats, dtype, {}, 20, 0.6, core.make_solver(True))
        self.assertEqual(out["label"], "directional gain")
        acts, comp, feats, dtype, authors = synthetic_world(signal="counts", seed=1, n_docs=8)
        out, res, _ = rb.one_run(acts, {}, comp, feats, dtype, {}, 20, 0.6, core.make_solver(True))
        self.assertEqual(out["label"], "void")                                         # fewer than 10 clusters
        self.assertIsNone(res)

    def test_positive_control_reports_a_number(self):
        import run_benchmark as rb
        acts, comp, feats, dtype, authors = synthetic_world(signal="counts", seed=2, n_docs=3)
        t = core.build_tables(acts, comp, dtype)
        pc = rb.positive_control(t, feats)
        self.assertEqual(pc["assays"], 3)
        self.assertIsNotNone(pc["mean_spearman"])


if __name__ == "__main__":
    unittest.main()
