#!/usr/bin/env python3
"""Simulated 2D particle tracks, a small mode classifier and a crossing fraction (T-0961, stage 1).

Simulation only: every parameter is a model setting, not a measurement, and no data is read.
Pure standard library. See done.md for the pre-registered thresholds.
"""
from __future__ import annotations

import math
import random
from functools import lru_cache

MODES = ("brownian", "hopping", "subdiffusive")

# Model settings (not measurements).
DT_S = 0.1            # frame interval
N_STEPS = 100         # frames per track (positions = N_STEPS + 1)
D0_UM2_S = 0.50       # diffusivity at the reference solids
W_REF_PCT = 2.0       # reference solids, percent (range convention of tools/discovery/mucus_rheology.py)
SOLIDS_COEFF_K = 0.35  # per percent solids: D_eff = D0 * exp(-K * (w - W_REF))
LOC_ERR_UM = 0.03     # localisation error sd per coordinate
DRIFT_UM_S = 0.05     # drift speed scale (per-track magnitude uniform in [0, scale], random direction)
HURST = 0.30          # fBm Hurst exponent (MSD exponent 2H = 0.6)
CTRW_ALPHA = 1.5      # waiting-time tail exponent for hopping
CROSS_DIST_UM = 2.0
CROSS_TIME_S = 10.0
SOLIDS_GRID_PCT = (1.5, 2.0, 3.0, 5.0, 7.5, 10.0)


def effective_diffusivity(solids_pct: float, d0: float = D0_UM2_S, k: float = SOLIDS_COEFF_K) -> float:
    """Obstruction model setting: higher solids, lower diffusivity."""
    return d0 * math.exp(-k * (solids_pct - W_REF_PCT))


@lru_cache(maxsize=8)
def _fgn_cholesky(n: int, hurst: float):
    cov = lambda k: 0.5 * (abs(k + 1) ** (2 * hurst) - 2 * abs(k) ** (2 * hurst) + abs(k - 1) ** (2 * hurst))
    c = [[cov(i - j) for j in range(n)] for i in range(n)]
    low = [[0.0] * n for _ in range(n)]
    for i in range(n):
        for j in range(i + 1):
            s = c[i][j] - sum(low[i][m] * low[j][m] for m in range(j))
            low[i][j] = math.sqrt(s) if i == j else s / low[j][j]
    return tuple(tuple(r[: i + 1]) for i, r in enumerate(low))


def _fbm_increments(rng: random.Random, n: int, hurst: float, scale: float):
    low = _fgn_cholesky(n, hurst)
    z = [rng.gauss(0.0, 1.0) for _ in range(n)]
    return [scale * sum(low[i][m] * z[m] for m in range(i + 1)) for i in range(n)]


def simulate_track(mode: str, rng: random.Random, d_um2_s: float = D0_UM2_S, n_steps: int = N_STEPS,
                   dt: float = DT_S, loc_err: float = LOC_ERR_UM, drift: float = DRIFT_UM_S):
    """One observed track as a list of (x, y) in um. Per-frame step scale is sqrt(2 D dt) in every mode."""
    if mode not in MODES:
        raise ValueError(f"unknown mode {mode!r}")
    sd = math.sqrt(2.0 * d_um2_s * dt)
    if mode == "brownian":
        dx = [rng.gauss(0, sd) for _ in range(n_steps)]
        dy = [rng.gauss(0, sd) for _ in range(n_steps)]
    elif mode == "subdiffusive":
        dx = _fbm_increments(rng, n_steps, HURST, sd)
        dy = _fbm_increments(rng, n_steps, HURST, sd)
    else:  # hopping: continuous-time random walk, Pareto waits, Gaussian hops of larger size
        hop_sd = sd * 3.0
        dx, dy = [0.0] * n_steps, [0.0] * n_steps
        t = 0.0
        while True:
            t += max(1.0, rng.paretovariate(CTRW_ALPHA))  # wait, in frames
            idx = int(t)
            if idx >= n_steps:
                break
            dx[idx] += rng.gauss(0, hop_sd)
            dy[idx] += rng.gauss(0, hop_sd)
    ang = rng.uniform(0, 2 * math.pi)
    v = rng.uniform(0, drift)
    vx, vy = v * math.cos(ang) * dt, v * math.sin(ang) * dt
    x = y = 0.0
    pts = [(rng.gauss(0, loc_err), rng.gauss(0, loc_err))]
    for i in range(n_steps):
        x += dx[i] + vx
        y += dy[i] + vy
        pts.append((x + rng.gauss(0, loc_err), y + rng.gauss(0, loc_err)))
    return pts


def simulate_dataset(n_per_mode: int, seed: int, **kw):
    """Return (tracks, labels) with fixed seed, modes interleaved."""
    rng = random.Random(seed)
    tracks, labels = [], []
    for _ in range(n_per_mode):
        for m in MODES:
            tracks.append(simulate_track(m, rng, **kw))
            labels.append(m)
    return tracks, labels


# ---------------------------------------------------------------- features

def _msd(track, lag):
    n = len(track) - lag
    return sum((track[i + lag][0] - track[i][0]) ** 2 + (track[i + lag][1] - track[i][1]) ** 2 for i in range(n)) / n


def msd_exponent(track, max_lag: int = 8) -> float:
    """Slope of log MSD against log lag over lags 1..max_lag (time-averaged MSD)."""
    xs = [math.log(l) for l in range(1, max_lag + 1)]
    ys = [math.log(max(_msd(track, l), 1e-12)) for l in range(1, max_lag + 1)]
    mx, my = sum(xs) / len(xs), sum(ys) / len(ys)
    return sum((a - mx) * (b - my) for a, b in zip(xs, ys)) / sum((a - mx) ** 2 for a in xs)


def non_gaussianity(track) -> float:
    """Excess kurtosis of pooled per-axis one-frame increments (0 for Gaussian steps)."""
    inc = []
    for i in range(len(track) - 1):
        inc.append(track[i + 1][0] - track[i][0])
        inc.append(track[i + 1][1] - track[i][1])
    m = sum(inc) / len(inc)
    m2 = sum((v - m) ** 2 for v in inc) / len(inc)
    m4 = sum((v - m) ** 4 for v in inc) / len(inc)
    return m4 / (m2 * m2) - 3.0 if m2 > 0 else 0.0


def straightness(track) -> float:
    """Net displacement divided by path length (1 = straight line)."""
    path = sum(math.dist(track[i], track[i + 1]) for i in range(len(track) - 1))
    return math.dist(track[0], track[-1]) / path if path > 0 else 0.0


FEATURE_NAMES = ("msd_exponent", "non_gaussianity", "straightness")


def features(track):
    return (msd_exponent(track), non_gaussianity(track), straightness(track))


# -------------------------------------------------------------- classifier

class NearestCentroid:
    """Standardised-feature nearest-centroid rule."""

    def fit(self, tracks, labels):
        feats = [features(t) for t in tracks]
        k = len(FEATURE_NAMES)
        self.mean = [sum(f[j] for f in feats) / len(feats) for j in range(k)]
        self.sd = [math.sqrt(sum((f[j] - self.mean[j]) ** 2 for f in feats) / len(feats)) or 1.0 for j in range(k)]
        self.centroids = {}
        for lab in sorted(set(labels)):
            rows = [self._z(f) for f, l in zip(feats, labels) if l == lab]
            self.centroids[lab] = [sum(r[j] for r in rows) / len(rows) for j in range(k)]
        return self

    def _z(self, f):
        return [(f[j] - self.mean[j]) / self.sd[j] for j in range(len(f))]

    def predict_one(self, track):
        z = self._z(features(track))
        return min(self.centroids, key=lambda lab: sum((a - b) ** 2 for a, b in zip(z, self.centroids[lab])))

    def predict(self, tracks):
        return [self.predict_one(t) for t in tracks]


def accuracy(pred, truth) -> float:
    return sum(p == t for p, t in zip(pred, truth)) / len(truth)


PRE_REGISTERED_RECOVERY = 0.80   # fixed in done.md before the first run
SHUFFLE_CEILING = 0.50
SHUFFLE_GAP = 0.25


def audit_recovery(clf, tracks, true_labels, threshold: float = PRE_REGISTERED_RECOVERY):
    """Pass only if accuracy against the TRUE labels is strictly above the pre-stated rate."""
    acc = accuracy(clf.predict(tracks), true_labels)
    return {"accuracy": acc, "threshold": threshold, "passed": acc > threshold}


def swap_labels(labels, a: str = "brownian", b: str = "subdiffusive"):
    """Planted defect: exchange two mode labels."""
    return [b if l == a else a if l == b else l for l in labels]


def shuffled(labels, seed: int):
    out = list(labels)
    random.Random(seed).shuffle(out)
    return out


# ---------------------------------------------------------- crossing model

def crossing_fraction(mode: str, solids_pct: float, n_particles: int = 400, seed: int = 7,
                      dist_um: float = CROSS_DIST_UM, time_s: float = CROSS_TIME_S,
                      k: float = SOLIDS_COEFF_K, loc_err: float = LOC_ERR_UM, drift: float = 0.0) -> float:
    """Share of particles whose observed track gets at least dist_um from its start within time_s.

    Model setting, not a measurement. Common random numbers: the same seed at every solids level, so
    only the solids setting changes the result. Drift defaults to 0 here.
    """
    d_eff = effective_diffusivity(solids_pct, k=k)
    n_steps = int(round(time_s / DT_S))
    rng = random.Random(seed)
    hit = 0
    for _ in range(n_particles):
        tr = simulate_track(mode, rng, d_um2_s=d_eff, n_steps=n_steps, loc_err=loc_err, drift=drift)
        if max(math.dist(tr[0], p) for p in tr) >= dist_um:
            hit += 1
    return hit / n_particles


def crossing_curve(mode: str, grid=SOLIDS_GRID_PCT, **kw):
    return [crossing_fraction(mode, w, **kw) for w in grid]


def is_non_increasing(vals) -> bool:
    return all(b <= a for a, b in zip(vals, vals[1:]))


def run_all(n_per_mode_train: int = 150, n_per_mode_test: int = 150):
    tr_x, tr_y = simulate_dataset(n_per_mode_train, seed=101)
    te_x, te_y = simulate_dataset(n_per_mode_test, seed=202)
    clf = NearestCentroid().fit(tr_x, tr_y)
    rec = audit_recovery(clf, te_x, te_y)
    shuf = NearestCentroid().fit(tr_x, shuffled(tr_y, 5))
    shuf_acc = accuracy(shuf.predict(te_x), te_y)
    swapped = NearestCentroid().fit(tr_x, swap_labels(tr_y))
    sw = audit_recovery(swapped, te_x, te_y)
    curves = {m: crossing_curve(m) for m in MODES}
    flat = {m: crossing_curve(m, k=0.0) for m in MODES}
    return {"recovery": rec, "shuffled_accuracy": shuf_acc, "swapped_audit": sw,
            "crossing_curves": curves, "zero_k_curves": flat}


if __name__ == "__main__":
    import json
    print(json.dumps(run_all(), indent=2))
