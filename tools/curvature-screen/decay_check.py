#!/usr/bin/env python3
"""Can a mixture of independent exponential decays explain these event times? A standard likelihood check.

    python decay_check.py --durations times.csv [--start 0.1] [--grid 0.01]    one duration per row, header optional
    python decay_check.py --counts bins.csv [--flat-background]  rows: bin_start,bin_end,count (last end may be inf)
    python decay_check.py --self-test

Two likelihood ratios are reported, each with a parametric-bootstrap p-value:
  relay   : best two-step relay against the best mixture of decays (the decision, at 1%)
  general : any shape at all against the best mixture of decays (a goodness-of-fit check)
The p-value is the largest over several null models (the fitted mixture and single decays at half, one and two times
the fitted lifetime), because one null model alone can give a cutoff that is too lenient.

A rejection has TWO readings: the events are not independent decays, or the instrument distorted the record. Missed short
events, a slow detector turn-on, and rounded times with uneven bins all make a plain single decay look like a relay. No statistic
computed from the same curve can tell these apart; it takes a control measurement. The methods are textbook ones.
"""
import argparse, csv, json, math, sys
import numpy as np

ALPHA, SEED, EM_STEPS = 0.01, 20261224, 600


def _exp_cdf(t, tau):
    return 1 - np.exp(-t[:, None] / tau[None, :])


def _relay_cdf(t, a, b):                      # a > b, both mean step times
    with np.errstate(invalid="ignore"):
        return 1 - (a * np.exp(-t[:, None] / a) - b * np.exp(-t[:, None] / b)) / (a - b)


def _cells(cdf):
    p = np.maximum(np.diff(cdf, axis=0), 0)
    s = p.sum(0)
    return p[:, s > 1e-9] / s[s > 1e-9]


class Model:
    """Cell probabilities, conditional on falling inside the recorded range, for mixtures and for relays."""

    def __init__(self, edges, flat=False):
        e = np.asarray(edges, float)
        if len(e) < 5 or np.any(np.diff(e) <= 0) or not np.all(np.isfinite(e[:-1])) or e[0] < 0:
            raise ValueError("need at least 4 bins with increasing, non-negative edges")
        if flat and not np.isfinite(e[-1]):
            raise ValueError("a flat background needs a finite last bin edge")
        self.e, self.flat = e, flat
        fin = e[np.isfinite(e)]
        lo, span = np.diff(fin).min(), fin[-1] - fin[0]
        self.mix = _cells(_exp_cdf(e - e[0], np.geomspace(lo / 4, span * 30, 45)))
        means, ratios = np.geomspace(lo, span * 2, 60), np.array([1.05, 1.3, 1.7, 2.3, 3.2, 4.5, 7, 12, 25])
        m, r = (g.ravel() for g in np.meshgrid(means, ratios))
        self.relay = _cells(_relay_cdf(e, m * r / (1 + r), m / (1 + r)))
        if flat:
            u = (np.diff(e) / span)[:, None]
            self.mix = np.hstack([self.mix, u])
            self.relay = np.hstack([(1 - b) * self.relay + b * u for b in (0, .03, .07, .12, .18, .25, .35, .5, .7)])
        self.logrelay = np.log(np.maximum(self.relay, 1e-300))

    def single(self, tau):
        return _cells(_exp_cdf(self.e - self.e[0], np.array([tau])))[:, 0]

    def fit(self, n):
        """n: (reps, bins). Returns the relay and general statistics and the fitted mixture's cell probabilities."""
        n = np.atleast_2d(np.asarray(n, float))
        N, w = n.sum(1, keepdims=True), np.full((len(n), self.mix.shape[1]), 1 / self.mix.shape[1])
        for _ in range(EM_STEPS):
            w *= ((n / np.maximum(w @ self.mix.T, 1e-300)) @ self.mix) / N
        p = w @ self.mix.T
        mix = (n * np.log(np.maximum(p, 1e-300))).sum(1)
        sat = (n * np.log(np.maximum(n / N, 1e-300))).sum(1)
        return 2 * ((n @ self.logrelay).max(1) - mix), 2 * (sat - mix), p


def check(counts, edges, flat=False, reps=999, seed=SEED):
    n = np.asarray(counts, float)
    if len(n) != len(edges) - 1 or np.any(n < 0) or np.any(n != np.round(n)):
        raise ValueError("counts must be whole, non-negative numbers, one per bin (do not subtract a background first)")
    if n.sum() < 50:
        raise ValueError("fewer than 50 events: too few to say anything")
    M, rng, N = Model(edges, flat), np.random.default_rng(seed), int(n.sum())
    relay, general, p = M.fit(n)
    e = M.e
    taus = np.geomspace(np.diff(e[np.isfinite(e)]).min() / 4, (e[np.isfinite(e)][-1] - e[0]) * 30, 200)
    tau = float(taus[np.argmax([(n * np.log(np.maximum(M.single(t), 1e-300))).sum() for t in taus])])
    nulls = {"fitted mixture": p[0] / p[0].sum()}
    bg = 0.0
    if flat:                                   # single decays keep the fitted share of flat background
        u = np.diff(e) / (e[-1] - e[0])
        grid = [(b, t) for b in np.linspace(0, .9, 31) for t in taus[::4]]
        bg, tau = max(grid, key=lambda g: (n * np.log(np.maximum((1 - g[0]) * M.single(g[1]) + g[0] * u, 1e-300))).sum())
    for f in (.5, 1, 2):
        q = M.single(tau * f)
        nulls[f"single decay x{f:g}"] = (1 - bg) * q + bg * u if flat else q
    pv = {"relay": 0.0, "general": 0.0}
    for q in nulls.values():
        a, b, _ = M.fit(rng.multinomial(N, q / q.sum(), size=reps))
        pv["relay"] = max(pv["relay"], (1 + (a >= relay[0]).sum()) / (reps + 1))
        pv["general"] = max(pv["general"], (1 + (b >= general[0]).sum()) / (reps + 1))
    rej = pv["relay"] <= ALPHA
    return {"events": N, "bins": len(n), "flat_background_fitted": flat, "bootstrap_draws_per_null": reps,
            "relay_statistic": round(float(relay[0]), 3), "relay_p": round(float(pv["relay"]), 5),
            "general_statistic": round(float(general[0]), 3), "general_p": round(float(pv["general"]), 5),
            "rejects_independent_decays": bool(rej),
            "reading": ("Independent decays do not fit and a two-step relay fits better. Either the process is not a set of independent "
                        "decays, or the instrument distorted the record (missed short events, slow turn-on, or counts whose bins do not line up with the clock step). "
                        "Only a control measurement can tell which." if rej else
                        "Independent decays were not ruled out by the relay test. That does not show they are the right model.")}


def bin_durations(x, start=0.0, bins=24, grid=None):
    x = np.asarray(x, float)
    if np.any(~np.isfinite(x)) or np.any(x < 0):
        raise ValueError("durations must be finite and non-negative")
    if grid is None:
        if len(x) >= 50 and len(np.unique(x)) < .6 * len(x):
            raise ValueError("many durations repeat, so they look rounded or counted in frames; pass --grid with the step size "
                             "(without it a plain decay can be mistaken for a relay)")
        x = x[x >= start] - start             # a decay restarts itself, so a clean cut at `start` is safe
        cell = None
    else:
        k = np.round(x / grid)
        if grid <= 0 or np.any(np.abs(x - k * grid) > .01 * grid):
            raise ValueError("durations do not lie on the stated grid")
        first = math.floor(start / grid + 1e-6) + 1   # the first step at or above the cut may be only partly observed
        x = (k[k >= first] - first + .5) * grid
        cell = grid
    if len(x) < 50:
        raise ValueError("fewer than 50 events: too few to say anything")
    width = 4 * x.mean() / bins
    if cell:                                  # every bin holds the same whole number of grid steps
        width = cell * max(1, round(width / cell))
        bins = max(4, int(np.ceil(4 * x.mean() / width)))
    e = np.r_[width * np.arange(bins + 1), np.inf]
    return np.histogram(x, e)[0], e


def early_dependence(x, start=0.0, reps=999, grid=None):
    """The same check after cutting the earliest 10% and 25% of events."""
    x = np.asarray(x, float)
    x = x[x >= start]
    out = []
    for f in (0, .10, .25):
        s = start if f == 0 else float(np.quantile(x, f))
        r = check(*bin_durations(x, s, grid=grid), reps=reps)
        out.append({"start": s, "events": r["events"], "relay_p": r["relay_p"], "rejects": r["rejects_independent_decays"]})
    return out


def _rows(path):
    with open(path, newline="", encoding="utf-8-sig") as f:
        rows = [r for r in csv.reader(f) if r and r[0].strip()]
    try:
        float(rows[0][0])
    except ValueError:
        rows = rows[1:]
    return [[float(c) for c in r] for r in rows]


def self_test():
    rng = np.random.default_rng(1)
    plain = check(*bin_durations(rng.exponential(1, 600)), reps=199)
    relay = check(*bin_durations(rng.exponential(.6, 600) + rng.exponential(.4, 600)), reps=199)
    assert not plain["rejects_independent_decays"] and relay["rejects_independent_decays"], (plain, relay)
    print("self-test passed")


def main(argv=None):
    ap = argparse.ArgumentParser(description="Likelihood check: can independent decays explain these event times?")
    g = ap.add_mutually_exclusive_group(required=True)
    g.add_argument("--durations")
    g.add_argument("--counts")
    g.add_argument("--self-test", action="store_true")
    ap.add_argument("--start", type=float, default=0.0, help="ignore durations shorter than this (use the known dead time)")
    ap.add_argument("--grid", type=float, help="step size, if durations are rounded or counted in frames")
    ap.add_argument("--flat-background", action="store_true", help="fit a constant background (binned counts only)")
    ap.add_argument("--reps", type=int, default=999)
    a = ap.parse_args(argv)
    if a.self_test:
        return self_test()
    if a.reps < 199:
        ap.error("--reps must be at least 199 for a test at 1%")
    if a.durations:
        if a.flat_background:
            ap.error("--flat-background needs --counts with a finite last bin")
        x = [r[0] for r in _rows(a.durations)]
        res = check(*bin_durations(x, a.start, grid=a.grid), reps=a.reps)
        res["after_cutting_early_events"] = early_dependence(x, a.start, a.reps, a.grid)[1:]
        res["about_the_cuts"] = ("A real relay and an instrument fault both fade when early events are cut, so fading does not settle "
                                 "which one it is. It shows where the evidence sits.")
    else:
        if a.start or a.grid:
            ap.error("--start and --grid apply to --durations; drop the early bins from the counts file instead")
        r = _rows(a.counts)
        if any(abs(r[i][1] - r[i + 1][0]) > 1e-9 * max(1, abs(r[i][1])) for i in range(len(r) - 1)):
            ap.error("bins must be contiguous")
        res = check([q[2] for q in r], [q[0] for q in r] + [r[-1][1]], a.flat_background, a.reps)
    print(json.dumps(res, indent=2))


if __name__ == "__main__":
    sys.exit(main())
