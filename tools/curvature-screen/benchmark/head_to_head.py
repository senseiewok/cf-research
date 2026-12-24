#!/usr/bin/env python3
"""False alarms and power of decay_check.py, beside CV^2 and the three-reading test, on the same simulated events.
Writes head_to_head.json. Three-reading window chosen with hindsight, in its favour. All tests at 1%."""
import json, sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
import numpy as np
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
import decay_check as dc

RUNS, REPS = 400, 199


def draw(kind, n, rng):
    if kind == "single decay": return rng.exponential(1, n)
    if kind == "mixture of two decays": return np.where(rng.random(n) < .6, rng.exponential(.4, n), rng.exponential(1.9, n))
    if kind == "relay, ratio 1.5": return rng.exponential(.6, n) + rng.exponential(.4, n)
    if kind == "relay, ratio 3": return rng.exponential(.75, n) + rng.exponential(.25, n)
    if kind == "relay, ratio 10": return rng.exponential(10 / 11, n) + rng.exponential(1 / 11, n)
    if kind == "three equal steps": return rng.gamma(3, 1 / 3, n)
    x = rng.exponential(1, 4 * n)
    if kind == "FAULT short events missed": return x[x > .1][:n]
    if kind == "FAULT slow turn-on": return x[rng.random(4 * n) < 1 - np.exp(-x / .1)][:n]
    raise ValueError(kind)


KINDS = ["single decay", "mixture of two decays", "relay, ratio 1.5", "relay, ratio 3", "relay, ratio 10", "three equal steps",
         "FAULT short events missed", "FAULT slow turn-on"]


def simple(x):
    out = [-np.var(x, ddof=1) / np.mean(x) ** 2]
    for d in np.arange(.2, 1.6, .1) * np.mean(x):
        y = np.histogram(x, d * np.arange(4))[0].astype(float)
        out.append(-(y[0] * y[2] - y[1] ** 2) / np.sqrt(max(y[2] ** 2 * y[0] + y[0] ** 2 * y[2] + 4 * y[1] ** 3, 1e-9)))
    return out


def job(a):
    k, n = a
    rng = np.random.default_rng([20261224, KINDS.index(k), n])
    cut = np.quantile([simple(rng.exponential(1, n)) for _ in range(10000)], .99, axis=0)
    sim = np.mean([np.array(simple(draw(k, n, rng))) > cut for _ in range(4000)], 0)
    new = [dc.check(*dc.bin_durations(draw(k, n, rng)), reps=REPS, seed=int(rng.integers(1 << 31))) for _ in range(RUNS)]
    return {"case": k, "events": n, "likelihood_relay": np.mean([r["relay_p"] <= .01 for r in new]),
            "likelihood_general": np.mean([r["general_p"] <= .01 for r in new]), "cv2": float(sim[0]), "three_reading_best_window": float(sim[1:].max())}


if __name__ == "__main__":
    with ProcessPoolExecutor(8) as ex:
        rows = list(ex.map(job, [(k, n) for n in (100, 300, 1000) for k in KINDS]))
    for r in rows: print({k: (round(v, 3) if isinstance(v, float) else v) for k, v in r.items()})
    (HERE / "head_to_head.json").write_text(json.dumps({"alpha": .01, "runs": RUNS, "bootstrap_draws_per_null": REPS, "runs_simple_tests": 4000, "rows": rows}, indent=1) + "\n", encoding="utf-8")
