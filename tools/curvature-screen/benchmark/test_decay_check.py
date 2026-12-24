import contextlib, io, json, sys, tempfile, unittest
from pathlib import Path
import numpy as np
ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(ROOT / "benchmark" / "whole_sample"))
import decay_check as dc


class DecayCheckTests(unittest.TestCase):
    def setUp(self):
        self.rng = np.random.default_rng(3)

    def ask(self, x, **k):
        return dc.check(*dc.bin_durations(x, **k), reps=199)

    def test_plain_decay_and_mixture_are_not_rejected(self):
        self.assertFalse(self.ask(self.rng.exponential(2.0, 800))["rejects_independent_decays"])
        x = np.r_[self.rng.exponential(.4, 500), self.rng.exponential(2, 300)]
        self.assertFalse(self.ask(x)["rejects_independent_decays"])

    def test_relay_is_rejected_and_the_reading_names_the_instrument(self):
        r = self.ask(self.rng.exponential(.7, 500) + self.rng.exponential(.3, 500))
        self.assertTrue(r["rejects_independent_decays"])
        self.assertIn("instrument", r["reading"])

    def test_missed_short_events_fool_it_and_start_repairs_it(self):
        x = self.rng.exponential(1, 6000)
        x = x[x > .1]
        self.assertTrue(self.ask(x)["rejects_independent_decays"])
        self.assertFalse(self.ask(x, start=.1)["rejects_independent_decays"])

    def test_rounded_times_need_the_grid_and_then_behave(self):
        x = self.rng.exponential(5, 2000)
        for y in (np.ceil(x), np.round(x), np.floor(x)):
            with self.assertRaises(ValueError):
                dc.bin_durations(y)
            self.assertFalse(self.ask(y, grid=1.0)["rejects_independent_decays"])
        relay = np.ceil(self.rng.exponential(6, 1000) + self.rng.exponential(4, 1000))
        self.assertTrue(self.ask(relay, grid=1.0)["rejects_independent_decays"])
        with self.assertRaises(ValueError):
            dc.bin_durations(x, grid=1.0)

    def test_flat_background(self):
        e = np.linspace(0, 6, 25)
        bg = self.rng.random(150) * 6
        plain = np.histogram(np.r_[self.rng.exponential(1, 850), bg], e)[0]
        relay = np.histogram(np.r_[self.rng.exponential(.6, 850) + self.rng.exponential(.4, 850), bg], e)[0]
        self.assertFalse(dc.check(plain, e, True, 199)["rejects_independent_decays"])
        self.assertTrue(dc.check(relay, e, True, 199)["rejects_independent_decays"])

    def test_late_first_bin(self):
        x = self.rng.exponential(1, 40000)
        e = np.linspace(5, 9, 13)
        self.assertFalse(dc.check(np.histogram(x, e)[0], e, reps=199)["rejects_independent_decays"])

    def test_bad_input_is_refused(self):
        for c, e in (([10, 20, 30.5, 40], [0, 1, 2, 3, 4]), ([10, -1, 30, 40], [0, 1, 2, 3, 4]), ([1, 1, 1, 1], [0, 1, 2, 3, 4]),
                     ([30, 30, 30], [0, 1, 2, 3]), ([30, 30, 30, 30], [0, 1, 1, 3, 4])):
            with self.assertRaises(ValueError):
                dc.check(c, e)
        with self.assertRaises(ValueError):
            dc.check([30] * 4, [0, 1, 2, 3, np.inf], flat=True)

    def test_command_line_reads_counts(self):
        with tempfile.TemporaryDirectory() as d:
            f = Path(d) / "c.csv"
            f.write_text("start,end,count\n0,1,400\n1,2,240\n2,3,150\n3,4,90\n4,inf,120\n", encoding="utf-8")
            out = io.StringIO()
            with contextlib.redirect_stdout(out):
                dc.main(["--counts", str(f), "--reps", "199"])
            self.assertEqual(json.loads(out.getvalue())["events"], 1000)


class OldReportTests(unittest.TestCase):
    def test_no_agreement_is_claimed_when_the_likelihood_fit_did_not_run(self):
        import run_on_patches as rp
        rng = np.random.default_rng(4)
        for x in (rng.exponential(1, 300), rng.exponential(.5, 300) + rng.exponential(.5, 300)):
            r = rp.run({"wt": {"p1": list(x)}}, dead_time=.001, compare=False, power_reps=50)
            self.assertIn("likelihood analysis not run", r["constructs"]["wt"]["outcome_reading"])


if __name__ == "__main__":
    unittest.main()
