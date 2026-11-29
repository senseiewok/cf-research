#!/usr/bin/env python3
"""Worst-case false-alarm simulator for the whole-sample CV^2 screen (T-0964, step 2).

Simulation only. Tier T0, not read by an outside reader. The parameter box and the prediction are fixed in done.md,
which was written before any run.  No CFTR recording is analysed.

Pieces:
  - reversible Markov schemes built so that detailed balance holds by construction;
  - a vectorised Gillespie simulator feeding a streaming instrument model (missed events, burst criterion);
  - burst rules for 1 to 3 channels ("union", "nonoverlap");
  - the package's calibrated CV^2 threshold, reused from benchmark/whole_sample/run_on_patches.py.
"""
import math
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(os.path.dirname(HERE), "whole_sample"))
import run_on_patches as rop  # noqa: E402  (reused statistic, adjust(), and calibrated Null)

SEED = 20261128
N_BURSTS = 100
PAD = 5e5
BIG = 1e6

BOX = {
    "burst_mean_s": (0.15, 1.0),
    "interburst_mean_s": (0.5, 10.0),
    "flicker_tau_s": (0.001, 0.030),
    "flicker_ratio": (0.003, 0.3),
    "t_res_s": (0.0018, 0.006),
    "t_crit_s": (0.020, 0.200),
    "n_channels": (1, 2, 3),
}


# ----------------------------------------------------------------------------- schemes

def stationary(Q):
    """Stationary distribution of a CTMC generator (rows sum to zero)."""
    S = Q.shape[0]
    A = np.vstack([Q.T, np.ones(S)])
    b = np.zeros(S + 1)
    b[-1] = 1.0
    pi, *_ = np.linalg.lstsq(A, b, rcond=None)
    return pi


def detailed_balance_error(Q):
    """Max relative violation of pi_i q_ij = pi_j q_ji over all pairs (0 for a reversible chain)."""
    pi = stationary(Q)
    flux = pi[:, None] * Q
    np.fill_diagonal(flux, 0.0)
    scale = max(float(np.abs(flux).max()), 1e-300)
    return float(np.abs(flux - flux.T).max() / scale)


def is_reversible(Q, tol=1e-8):
    return detailed_balance_error(Q) < tol


def build_Q(theta):
    """Generator matrix, open mask and labels from the parameter dict. Detailed balance by construction."""
    names = ["C"]
    if theta["has_c2"]:
        names.append("C2")
    names.append("O1")
    if theta["has_o2"]:
        names.append("O2")
    names.append("F1")
    if theta["n_flick"] == 2:
        names.append("F2")
    idx = {n: i for i, n in enumerate(names)}
    S = len(names)
    Q = np.zeros((S, S))
    logpi = {"C": 0.0, "C2": theta["lp_c2"], "O1": theta["lp_o1"], "O2": theta["lp_o2"]}
    g = theta["g"]
    edges = []
    if theta["has_c2"]:
        edges += [("C", "C2", theta["lv"][0]), ("C2", "O1", theta["lv"][1])]
    else:
        edges += [("C", "O1", theta["lv"][1])]
    if theta["has_o2"]:
        edges += [("O1", "O2", theta["lv"][2])]
        if theta["loop"]:
            edges += [("C", "O2", theta["lv"][3])]
    for a, b, lv in edges:
        v = g * 10.0 ** lv
        w = math.sqrt(10.0 ** (logpi[b] - logpi[a]))
        Q[idx[a], idx[b]] = v * w
        Q[idx[b], idx[a]] = v / w
    # flickers: rate F->O = 1/tau, O->F = (1/tau) * (pi_F / pi_O)
    host2 = "O2" if (theta["has_o2"] and theta["flick2_on_o2"]) else "O1"
    for fname, host, tau, ratio in (("F1", "O1", theta["tau1"], theta["ratio1"]),
                                    ("F2", host2, theta.get("tau2"), theta.get("ratio2"))):
        if fname not in idx:
            continue
        Q[idx[fname], idx[host]] = 1.0 / tau
        Q[idx[host], idx[fname]] = ratio / tau
    np.fill_diagonal(Q, 0.0)
    np.fill_diagonal(Q, -Q.sum(axis=1))
    open_mask = np.array([n.startswith("O") for n in names], dtype=np.int8)
    return Q, open_mask, names


def sample_theta(rng):
    th = {
        "has_c2": int(rng.random() < 0.5),
        "has_o2": int(rng.random() < 0.6),
        "n_flick": int(1 + (rng.random() < 0.4)),
        "flick2_on_o2": int(rng.random() < 0.5),
        "loop": int(rng.random() < 0.3),
        "lp_c2": float(rng.uniform(-2, 2)),
        "lp_o1": float(rng.uniform(-2, 2)),
        "lp_o2": float(rng.uniform(-2, 2)),
        "lv": [float(x) for x in rng.uniform(-1, 1, 4)],
        "tau1": float(10 ** rng.uniform(math.log10(BOX["flicker_tau_s"][0]), math.log10(BOX["flicker_tau_s"][1]))),
        "tau2": float(10 ** rng.uniform(math.log10(BOX["flicker_tau_s"][0]), math.log10(BOX["flicker_tau_s"][1]))),
        "ratio1": float(10 ** rng.uniform(math.log10(BOX["flicker_ratio"][0]), math.log10(BOX["flicker_ratio"][1]))),
        "ratio2": float(10 ** rng.uniform(math.log10(BOX["flicker_ratio"][0]), math.log10(BOX["flicker_ratio"][1]))),
        "t_res": float(10 ** rng.uniform(math.log10(BOX["t_res_s"][0]), math.log10(BOX["t_res_s"][1]))),
        "t_crit": float(10 ** rng.uniform(math.log10(BOX["t_crit_s"][0]), math.log10(BOX["t_crit_s"][1]))),
        "target_burst": float(10 ** rng.uniform(math.log10(BOX["burst_mean_s"][0]), math.log10(BOX["burst_mean_s"][1]))),
        "g": 1.0,
    }
    return th


def clip_theta(th):
    """Keep every continuous parameter inside the box (used after a hill-climb perturbation)."""
    def clipl(x, lo, hi):
        return float(min(max(x, lo), hi))
    th["lp_c2"], th["lp_o1"], th["lp_o2"] = (clipl(th[k], -2, 2) for k in ("lp_c2", "lp_o1", "lp_o2"))
    th["lv"] = [clipl(x, -1, 1) for x in th["lv"]]
    for k in ("tau1", "tau2"):
        th[k] = clipl(th[k], *BOX["flicker_tau_s"])
    for k in ("ratio1", "ratio2"):
        th[k] = clipl(th[k], *BOX["flicker_ratio"])
    th["t_res"] = clipl(th["t_res"], *BOX["t_res_s"])
    th["t_crit"] = clipl(th["t_crit"], *BOX["t_crit_s"])
    th["target_burst"] = clipl(th["target_burst"], *BOX["burst_mean_s"])
    return th


# ----------------------------------------------------------------------------- instrument model

class BurstMachine:
    """Streaming instrument model, vectorised over chains.

    Input: (level, dwell) steps of a Markov chain, one step per chain at a time.
    Stage 0 merges consecutive steps at the same level into runs.
    Stage 1 applies the missed-event rule: a run shorter than t_res is absorbed into the current event together with
            the run that follows it (which has the current event's level).
    Stage 2 builds bursts: openings joined by closures shorter than t_crit; a closure of at least t_crit ends a burst.
            Duration = start of first opening to end of last opening. The first burst of each chain is skipped.
    """

    def __init__(self, M, t_res, t_crit, bmax):
        self.M, self.t_res, self.t_crit, self.bmax = M, t_res, t_crit, bmax
        self.t = np.zeros(M)
        self.r_lev = np.full(M, -1, dtype=np.int8)
        self.r_len = np.zeros(M)
        self.r_start = np.zeros(M)
        self.e_lev = np.full(M, -1, dtype=np.int8)
        self.e_len = np.zeros(M)
        self.e_start = np.zeros(M)
        self.pending = np.zeros(M, dtype=bool)
        self.in_burst = np.zeros(M, dtype=bool)
        self.b_start = np.zeros(M)
        self.b_len = np.zeros(M)
        self.pend_c = np.zeros(M)
        self.skipped = np.zeros(M, dtype=bool)
        self.count = np.zeros(M, dtype=np.int64)
        self.bs = np.full((M, bmax), PAD)
        self.bd = np.zeros((M, bmax))

    def step(self, level, d, act):
        t0 = self.t
        same = self.r_lev == level
        flush = act & (self.r_lev >= 0) & ~same
        if flush.any():
            self._feed(flush, self.r_lev, self.r_len, self.r_start)
        newrun = act & ((self.r_lev < 0) | ~same)
        cont = act & ~newrun
        self.r_start = np.where(newrun, t0, self.r_start)
        self.r_len = np.where(newrun, d, np.where(cont, self.r_len + d, self.r_len))
        self.r_lev = np.where(act, level, self.r_lev)
        self.t = np.where(act, t0 + d, t0)

    def _feed(self, m, lev, ln, st):
        none = self.e_lev < 0
        begin_none = m & none & (ln >= self.t_res)
        cur = m & ~none
        mp = cur & self.pending
        sh = cur & ~self.pending & (ln < self.t_res)
        ne = cur & ~self.pending & (ln >= self.t_res)
        if ne.any():
            self._emit(ne, self.e_lev, self.e_len, self.e_start)
        self.e_len = np.where(mp | sh, self.e_len + ln, self.e_len)
        self.pending = np.where(mp, False, np.where(sh, True, self.pending))
        beg = begin_none | ne
        self.e_lev = np.where(beg, lev, self.e_lev)
        self.e_len = np.where(beg, ln, self.e_len)
        self.e_start = np.where(beg, st, self.e_start)
        self.pending = np.where(beg, False, self.pending)

    def _emit(self, m, lev, ln, st):
        is_open = m & (lev == 1)
        start_b = is_open & ~self.in_burst
        cont_b = is_open & self.in_burst
        self.b_start = np.where(start_b, st, self.b_start)
        self.b_len = np.where(start_b, ln, np.where(cont_b, self.b_len + self.pend_c + ln, self.b_len))
        self.pend_c = np.where(is_open, 0.0, self.pend_c)
        self.in_burst = self.in_burst | start_b
        isc = m & (lev == 0) & self.in_burst
        endb = isc & (ln >= self.t_crit)
        self.pend_c = np.where(isc & ~endb, ln, self.pend_c)
        if endb.any():
            rows = np.flatnonzero(endb)
            first = ~self.skipped[rows]
            self.skipped[rows[first]] = True
            rows = rows[~first]
            idx = self.count[rows]
            ok = idx < self.bmax
            rows, idx = rows[ok], idx[ok]
            self.bs[rows, idx] = self.b_start[rows]
            self.bd[rows, idx] = self.b_len[rows]
            self.count[rows] += 1
            self.in_burst = np.where(endb, False, self.in_burst)
            self.pend_c = np.where(endb, 0.0, self.pend_c)


def scalar_reference(levels, lens, t_res, t_crit):
    """Plain-Python version of the same instrument model, used by the unit tests. Returns [(start, dur), ...]."""
    runs = []
    t = 0.0
    for lev, d in zip(levels, lens):
        if runs and runs[-1][0] == lev:
            runs[-1][1] += d
        else:
            runs.append([lev, d, t])
        t += d
    events = []
    cur, pending = None, False
    for lev, ln, st in runs[:-1]:  # the last run is never flushed
        if cur is None:
            if ln >= t_res:
                cur = [lev, ln, st]
                pending = False
            continue
        if pending:
            cur[1] += ln
            pending = False
        elif ln < t_res:
            cur[1] += ln
            pending = True
        else:
            events.append(tuple(cur))
            cur = [lev, ln, st]
            pending = False
    bursts, skipped = [], False
    in_b, b_start, b_len, pend_c = False, 0.0, 0.0, 0.0
    for lev, ln, st in events:
        if lev == 1:
            if not in_b:
                in_b, b_start, b_len = True, st, ln
            else:
                b_len += pend_c + ln
            pend_c = 0.0
        elif in_b:
            if ln >= t_crit:
                if not skipped:
                    skipped = True
                else:
                    bursts.append((b_start, b_len))
                in_b, pend_c = False, 0.0
            else:
                pend_c = ln
    return bursts


class TooManySteps(RuntimeError):
    pass


MAX_EVAL_STEPS = 150000     # a scheme needing more Gillespie steps per chain than this is rejected as unaffordable
MAX_PILOT_STEPS = 60000


def simulate_bursts(Q, open_mask, M, H, t_res, t_crit, rng, bmax, start_state=0, max_steps=MAX_EVAL_STEPS):
    """Vectorised Gillespie over M independent chains up to clock H. Returns the BurstMachine.
    Raises TooManySteps when the loop exceeds max_steps (the scheme is then too fast to simulate within budget)."""
    q = -np.diag(Q)
    P = np.where(q[:, None] > 0, Q / np.where(q[:, None] > 0, q[:, None], 1.0), 0.0)
    np.fill_diagonal(P, 0.0)
    cum = np.cumsum(P, axis=1)
    S = Q.shape[0]
    mach = BurstMachine(M, t_res, t_crit, bmax)
    s = np.full(M, start_state, dtype=np.int64)
    inv_q = 1.0 / q
    steps = 0
    while True:
        act = mach.t < H
        if not act.any():
            break
        steps += 1
        if steps > max_steps:
            raise TooManySteps(steps)
        d = rng.exponential(inv_q[s])
        u = rng.random(M)
        nxt = np.minimum((u[:, None] > cum[s]).sum(axis=1), S - 1)
        mach.step(open_mask[s], d, act)
        s = nxt
    mach.n_steps = steps
    return mach


# ----------------------------------------------------------------------------- scheme preparation

def pilot(theta, rng, M=300, H=300.0):
    Q, om, _ = build_Q(theta)
    bmax = 400
    try:
        mach = simulate_bursts(Q, om, M, H, theta["t_res"], theta["t_crit"], rng, bmax, max_steps=MAX_PILOT_STEPS)
    except TooManySteps:
        return None
    valid = mach.bs < PAD
    nb = valid.sum()
    if nb < 30:
        return None
    dur = mach.bd[valid]
    rate = nb / (M * H)
    mean_b = float(dur.mean())
    interburst = 1.0 / rate - mean_b
    frac_ret = float((dur >= theta["t_res"]).mean())
    return {"mean_burst": mean_b, "rate": float(rate), "interburst": float(interburst), "frac_ret": frac_ret,
            "steps_per_s": float(mach.n_steps / H)}


def eval_horizon(pil):
    r_ret = max(pil["rate"] * pil["frac_ret"], 1e-6)
    H1 = 1.6 * (N_BURSTS + 2) / r_ret
    return min(3.0 * H1, 60000.0)


def prepare(theta, rng):
    """Rescale the core rates so the detected mean burst hits the target; reject if outside the box.
    Returns (theta, info) or (None, reason)."""
    th = dict(theta)
    th["lv"] = list(theta["lv"])
    th["g"] = 1.0
    info = None
    for _ in range(4):
        Q, om, _ = build_Q(th)
        # time scale guess: the slowest core rate sets how long the pilot must run
        slow = max(1.0 / max(float(-np.diag(Q).min()), 1e-9), 0.0)
        H = 300.0
        info = pilot(th, rng, H=H)
        if info is None:
            return None, "pilot too few bursts"
        ratio = info["mean_burst"] / th["target_burst"]
        if abs(ratio - 1.0) < 0.12:
            break
        th["g"] = min(max(th["g"] * min(max(ratio, 0.2), 5.0), 1e-3), 1e3)
    else:
        info = pilot(th, rng, H=300.0)
        if info is None:
            return None, "pilot too few bursts"
    lo, hi = BOX["burst_mean_s"]
    ilo, ihi = BOX["interburst_mean_s"]
    if abs(info["mean_burst"] / th["target_burst"] - 1.0) > 0.15:
        return None, "burst target not reached"
    if not (lo * 0.85 <= info["mean_burst"] <= hi * 1.15):
        return None, "burst mean outside box"
    if not (ilo <= info["interburst"] <= ihi):
        return None, "interburst outside box"
    if not is_reversible(build_Q(th)[0]):
        return None, "not reversible"
    if info["steps_per_s"] * eval_horizon(info) > MAX_EVAL_STEPS * 0.5:
        return None, "unaffordable to simulate"
    th["pilot"] = info
    return th, "ok"


# ----------------------------------------------------------------------------- burst rules

def _flat_starts(bs, bmax):
    P = bs.shape[0]
    return (bs + (np.arange(P) * BIG)[:, None]).ravel()


def nonoverlap_keep(bs, bd, chans):
    """bs, bd: (C, P, bmax). Returns keep mask (len(chans), P, bmax): bursts overlapping no burst of another channel."""
    P, bmax = bs.shape[1], bs.shape[2]
    rows = (np.arange(P) * BIG)[:, None]
    base = (np.arange(P) * bmax)[:, None]
    keep = []
    for a in chans:
        k = bs[a] < PAD
        s, e = bs[a], bs[a] + bd[a]
        for b in chans:
            if b == a:
                continue
            fs = _flat_starts(bs[b], bmax)
            fe = (bs[b] + bd[b]).ravel()
            j = np.searchsorted(fs, e + rows, side="left") - 1
            valid = j >= base
            jj = np.clip(j, 0, fs.size - 1)
            ov = valid & (fe[jj] > s)
            k = k & ~ov
        keep.append(k)
    return np.array(keep)


def union_episodes(bs, bd, chans, p):
    """Merged episode durations for patch p over the given channels, in time order."""
    s = np.concatenate([bs[c, p][bs[c, p] < PAD] for c in chans])
    e = np.concatenate([(bs[c, p] + bd[c, p])[bs[c, p] < PAD] for c in chans])
    if s.size == 0:
        return np.empty(0)
    o = np.argsort(s, kind="stable")
    s, e = s[o], e[o]
    cm = np.maximum.accumulate(e)
    new = np.empty(s.size, dtype=bool)
    new[0] = True
    new[1:] = s[1:] > cm[:-1]
    gs = s[new]
    ge = np.maximum.reduceat(e, np.flatnonzero(new))
    return ge - gs


def first_n_adjusted(per_patch, t_res, n=N_BURSTS):
    """per_patch: list of arrays of burst durations in time order. Apply the plan's dead-time rule and take n."""
    out = np.full((len(per_patch), n), np.nan)
    short = 0
    for i, d in enumerate(per_patch):
        a = d[d >= t_res] - t_res
        if a.size >= n:
            out[i] = a[:n]
        else:
            short += 1
    ok = ~np.isnan(out[:, 0])
    return out[ok], short


def cell_durations(mach_arrays, rule, n_ch, t_res):
    """mach_arrays: (bs, bd) with shape (3, P, bmax). Returns (D (P_ok, N), n_short)."""
    bs, bd = mach_arrays
    P = bs.shape[1]
    chans = list(range(n_ch))
    if n_ch == 1:
        per = []
        for p in range(P):
            m = bs[0, p] < PAD
            per.append(bd[0, p][m])
    elif rule == "union":
        per = [union_episodes(bs, bd, chans, p) for p in range(P)]
    else:
        keep = nonoverlap_keep(bs, bd, chans)
        per = []
        for p in range(P):
            s = np.concatenate([bs[c, p][keep[i, p]] for i, c in enumerate(chans)])
            d = np.concatenate([bd[c, p][keep[i, p]] for i, c in enumerate(chans)])
            o = np.argsort(s, kind="stable")
            per.append(d[o])
    return first_n_adjusted(per, t_res)


# ----------------------------------------------------------------------------- evaluation

_null = rop.Null()
CELLS = (("n1", 1, "union"), ("n2_union", 2, "union"), ("n2_nonoverlap", 2, "nonoverlap"),
         ("n3_union", 3, "union"), ("n3_nonoverlap", 3, "nonoverlap"))


def wilson(k, n, z=1.96):
    if n == 0:
        return (float("nan"), float("nan"))
    p = k / n
    den = 1 + z * z / n
    c = (p + z * z / (2 * n)) / den
    h = z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / den
    return (c - h, c + h)


def evaluate(th, draws, seed_parts, chunk=2000, cells=CELLS):
    """Run `draws` patches for a prepared scheme and score every cell. Returns a dict of cell results."""
    Q, om, _ = build_Q(th)
    pil = th["pilot"]
    t_res, t_crit = th["t_res"], th["t_crit"]
    H = eval_horizon(pil)
    bmax = int(min(1.6 * pil["rate"] * H + 30, 3000))
    rng = np.random.default_rng([SEED, *seed_parts])
    store = {name: [] for name, _, _ in cells}
    short = {name: 0 for name, _, _ in cells}
    done = 0
    while done < draws:
        P = min(chunk, draws - done)
        mach = simulate_bursts(Q, om, 3 * P, H, t_res, t_crit, rng, bmax)
        bs = mach.bs.reshape(3, P, bmax)
        bd = mach.bd.reshape(3, P, bmax)
        for name, n_ch, rule in cells:
            D, sh = cell_durations((bs, bd), rule, n_ch, t_res)
            store[name].append(D)
            short[name] += sh
        done += P
    out = {}
    fc = 0.36 / t_res
    for name, n_ch, rule in cells:
        D = np.concatenate(store[name]) if store[name] else np.empty((0, N_BURSTS))
        n_ok = int(D.shape[0])
        res = {"n_draws": int(draws), "n_valid": n_ok, "n_short": int(short[name]), "H_s": float(H)}
        if n_ok < 0.9 * draws or n_ok < 50:
            res["evaluable"] = False
            out[name] = res
            continue
        cv = rop.cv2(D)
        mean_dur = float(D.mean())
        crit_cal = float(np.quantile(_null.draws(N_BURSTS, 0.0, dead_time=t_res, filter_cutoff=fc,
                                                 burst_criterion=t_crit, mean_duration=mean_dur), rop.ALPHA))
        crit_exp = float(np.quantile(_null.draws(N_BURSTS), rop.ALPHA))
        k_cal = int((cv < crit_cal).sum())
        k_exp = int((cv < crit_exp).sum())
        lo, hi = wilson(k_cal, n_ok)
        res.update({
            "evaluable": True,
            "mean_adjusted_duration_s": mean_dur,
            "mean_cv2": float(cv.mean()),
            "crit_calibrated": crit_cal,
            "crit_exponential": crit_exp,
            "false_alarm_calibrated": k_cal / n_ok,
            "false_alarm_calibrated_wilson95": [lo, hi],
            "false_alarm_exponential_null": k_exp / n_ok,
            "k_calibrated": k_cal,
        })
        out[name] = res
    return out


# ----------------------------------------------------------------------------- planted defect

def planted_irreversible_theta():
    """Cyclic one-way scheme C -> O1 -> O2 -> C (two sequential open steps), with brief flicker closures off.
    Not reversible: the detailed-balance check must flag it."""
    k1, k2, kc = 8.0, 12.0, 1.0
    Q = np.zeros((3, 3))
    Q[0, 1] = kc      # C -> O1
    Q[1, 2] = k1      # O1 -> O2
    Q[2, 0] = k2      # O2 -> C
    np.fill_diagonal(Q, -Q.sum(axis=1))
    return Q, np.array([0, 1, 1], dtype=np.int8)


def evaluate_generic(Q, open_mask, t_res, t_crit, draws, seed_parts, H, bmax=700, chunk=2000):
    """Single-channel false-alarm / rejection rate for an arbitrary generator (used for the planted defect and tests)."""
    rng = np.random.default_rng([SEED, *seed_parts])
    mats = []
    done = 0
    while done < draws:
        P = min(chunk, draws - done)
        mach = simulate_bursts(Q, open_mask, P, H, t_res, t_crit, rng, bmax)
        bs, bd = mach.bs[None], mach.bd[None]
        D, _ = cell_durations((bs, bd), "union", 1, t_res)
        mats.append(D)
        done += P
    D = np.concatenate(mats)
    cv = rop.cv2(D)
    fc = 0.36 / t_res
    crit = float(np.quantile(_null.draws(N_BURSTS, 0.0, dead_time=t_res, filter_cutoff=fc, burst_criterion=t_crit,
                                         mean_duration=float(D.mean())), rop.ALPHA))
    return {"n_valid": int(D.shape[0]), "rejection_rate": float((cv < crit).mean()), "mean_cv2": float(cv.mean()),
            "crit_calibrated": crit}
