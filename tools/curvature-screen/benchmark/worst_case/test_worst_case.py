"""Unit tests for the worst-case false-alarm simulator (T-0964). Simulation code only; tier T0.

    python -m unittest discover -s tools/curvature-screen/benchmark/worst_case -v
"""
import os
import sys
import unittest

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import sim  # noqa: E402


class TestSchemes(unittest.TestCase):
    def test_generated_schemes_are_reversible(self):
        rng = np.random.default_rng(1)
        for _ in range(60):
            th = sim.sample_theta(rng)
            Q, om, names = sim.build_Q(th)
            self.assertTrue(np.allclose(Q.sum(axis=1), 0.0, atol=1e-9))
            self.assertTrue(sim.is_reversible(Q), (th, sim.detailed_balance_error(Q)))
            self.assertGreaterEqual(int(om.sum()), 1)

    def test_planted_irreversible_scheme_is_flagged(self):
        Q, om = sim.planted_irreversible_theta()
        self.assertFalse(sim.is_reversible(Q))
        self.assertGreater(sim.detailed_balance_error(Q), 0.5)

    def test_box_clip(self):
        rng = np.random.default_rng(2)
        th = sim.sample_theta(rng)
        th["t_res"] = 1.0
        th["tau1"] = 1e-6
        th = sim.clip_theta(th)
        self.assertLessEqual(th["t_res"], sim.BOX["t_res_s"][1])
        self.assertGreaterEqual(th["tau1"], sim.BOX["flicker_tau_s"][0])


class TestInstrument(unittest.TestCase):
    def test_vectorised_machine_matches_scalar_reference(self):
        rng = np.random.default_rng(3)
        M, T = 60, 400
        t_res, t_crit = 0.004, 0.05
        levels = rng.integers(0, 2, (M, T)).astype(np.int8)
        scale = np.where(rng.random((M, T)) < 0.4, 0.002, 0.08)
        dw = rng.exponential(scale)
        mach = sim.BurstMachine(M, t_res, t_crit, 400)
        for k in range(T):
            mach.step(levels[:, k], dw[:, k], np.ones(M, dtype=bool))
        nonempty = 0
        for i in range(M):
            ref = sim.scalar_reference(levels[i], dw[i], t_res, t_crit)
            got = [(mach.bs[i, j], mach.bd[i, j]) for j in range(int(mach.count[i]))]
            self.assertEqual(len(ref), len(got), i)
            for (rs, rd), (gs, gd) in zip(ref, got):
                self.assertAlmostEqual(rs, gs, places=9)
                self.assertAlmostEqual(rd, gd, places=9)
            nonempty += len(ref) > 0
        self.assertGreater(nonempty, 30)

    def test_hand_example_dead_time_and_burst_criterion(self):
        # runs: C 1.0 | O 0.5 | C 0.001 (missed) | O 0.5 | C 0.01 (intraburst) | O 0.2 | C 1.0 | O 0.3 | C 2.0 | O 1.0 | C 3.0 | O 0.5 (never flushed)
        lev = [0, 1, 0, 1, 0, 1, 0, 1, 0, 1, 0, 1]
        ln = [1.0, 0.5, 0.001, 0.5, 0.01, 0.2, 1.0, 0.3, 2.0, 1.0, 3.0, 0.5]
        ref = sim.scalar_reference(lev, ln, 0.002, 0.05)
        # the first burst (start 1.0) is skipped as start-up; the second starts at 3.211 and lasts 0.3
        self.assertEqual(len(ref), 1)
        self.assertAlmostEqual(ref[0][0], 1.0 + 0.5 + 0.001 + 0.5 + 0.01 + 0.2 + 1.0, places=9)
        self.assertAlmostEqual(ref[0][1], 0.3, places=9)
        # the first burst would have lasted 0.5 + 0.001 + 0.5 + 0.01 + 0.2 = 1.211
        mach = sim.BurstMachine(1, 0.002, 0.05, 10)
        for a, b in zip(lev, ln):
            mach.step(np.array([a], dtype=np.int8), np.array([b]), np.array([True]))
        self.assertEqual(int(mach.count[0]), 1)
        self.assertAlmostEqual(mach.bd[0, 0], 0.3, places=9)


class TestRules(unittest.TestCase):
    def setUp(self):
        P, bmax = 1, 6
        self.bs = np.full((2, P, bmax), sim.PAD)
        self.bd = np.zeros((2, P, bmax))
        for j, (s, d) in enumerate([(1.0, 1.0), (5.0, 1.0), (9.0, 1.0)]):
            self.bs[0, 0, j], self.bd[0, 0, j] = s, d
        for j, (s, d) in enumerate([(1.5, 1.0), (7.0, 1.0)]):
            self.bs[1, 0, j], self.bd[1, 0, j] = s, d

    def test_nonoverlap_drops_overlapping_bursts(self):
        keep = sim.nonoverlap_keep(self.bs, self.bd, [0, 1])
        self.assertEqual(keep[0, 0].tolist()[:3], [False, True, True])
        self.assertEqual(keep[1, 0].tolist()[:2], [False, True])

    def test_union_merges_overlaps(self):
        d = sim.union_episodes(self.bs, self.bd, [0, 1], 0)
        self.assertEqual(np.round(d, 6).tolist(), [1.5, 1.0, 1.0, 1.0])


class TestScreen(unittest.TestCase):
    def test_reversible_two_state_control_stays_near_nominal(self):
        Q = np.array([[-1.0, 1.0], [5.0, -5.0]])
        om = np.array([0, 1], dtype=np.int8)
        r = sim.evaluate_generic(Q, om, t_res=0.002, t_crit=0.005, draws=600, seed_parts=[900], H=260.0, bmax=500)
        self.assertGreaterEqual(r["n_valid"], 540)
        self.assertLess(r["rejection_rate"], 0.06)   # nominal 1%; loose bound for 600 draws
        self.assertGreater(r["mean_cv2"], 0.85)

    def test_planted_irreversible_scheme_is_rejected_by_the_screen(self):
        Q, om = sim.planted_irreversible_theta()
        self.assertFalse(sim.is_reversible(Q))
        r = sim.evaluate_generic(Q, om, t_res=0.002, t_crit=0.005, draws=400, seed_parts=[901], H=260.0, bmax=500)
        self.assertGreaterEqual(r["n_valid"], 360)
        self.assertGreater(r["rejection_rate"], 0.5)
        self.assertLess(r["mean_cv2"], 0.7)

    def test_prepare_returns_scheme_inside_box(self):
        rng = np.random.default_rng(11)
        found = None
        for _ in range(60):
            th, why = sim.prepare(sim.sample_theta(rng), rng)
            if th is not None:
                found = th
                break
        self.assertIsNotNone(found)
        info = found["pilot"]
        lo, hi = sim.BOX["burst_mean_s"]
        ilo, ihi = sim.BOX["interburst_mean_s"]
        self.assertTrue(lo * 0.85 <= info["mean_burst"] <= hi * 1.15)
        self.assertTrue(ilo <= info["interburst"] <= ihi)
        self.assertTrue(sim.is_reversible(sim.build_Q(found)[0]))

    def test_evaluate_reports_cells_and_confidence_interval(self):
        rng = np.random.default_rng(12)
        th = None
        for _ in range(80):
            th, why = sim.prepare(sim.sample_theta(rng), rng)
            if th is not None:
                break
        self.assertIsNotNone(th)
        out = sim.evaluate(th, 200, [902], chunk=200, cells=sim.CELLS[:1])
        c = out["n1"]
        self.assertTrue(c["evaluable"])
        lo, hi = c["false_alarm_calibrated_wilson95"]
        self.assertLessEqual(lo, c["false_alarm_calibrated"])
        self.assertGreaterEqual(hi, c["false_alarm_calibrated"])


if __name__ == "__main__":
    unittest.main()
