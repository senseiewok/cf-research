#!/usr/bin/env python3
"""Run the worst-case false-alarm search fixed in done.md (T-0964, step 2).

Simulation output, T0, not read by an outside reader. Not a result.

    python tools/curvature-screen/benchmark/worst_case/search.py            # full run (settings from done.md)
    python tools/curvature-screen/benchmark/worst_case/search.py --smoke    # tiny run to check the plumbing

Writes search_output.json next to this file.
"""
import argparse
import json
import math
import os
import sys
import time
from multiprocessing import Pool

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import sim  # noqa: E402

IN_SCOPE = ("n1", "n2_union", "n3_union")      # P1
SUB = ("n2_nonoverlap", "n3_nonoverlap")       # P2

N_SCHEMES = 300
SCREEN_DRAWS = 3000
CONFIRM_DRAWS = 20000
TOP_K = 20
CLIMB_STARTS = 5
CLIMB_ROUNDS = 3
CLIMB_NEIGHBOURS = 8


def worst(cells, names):
    vals = [(c["false_alarm_calibrated"], n) for n, c in cells.items() if n in names and c.get("evaluable")]
    return max(vals) if vals else (-1.0, None)


def screen_task(args):
    sid, draws = args
    rng = sim.np.random.default_rng([sim.SEED, sid, 0])
    th = None
    tries = 0
    reasons = {}
    while tries < 40:
        tries += 1
        th, why = sim.prepare(sim.sample_theta(rng), rng)
        if th is not None:
            break
        reasons[why] = reasons.get(why, 0) + 1
    if th is None:
        return {"scheme_id": sid, "accepted": False, "reasons": reasons}
    cells = sim.evaluate(th, draws, [sid, 1])
    return {"scheme_id": sid, "accepted": True, "theta": th, "cells": cells, "tries": tries}


def confirm_task(args):
    sid, th, draws, tag = args
    cells = sim.evaluate(th, draws, [sid, 2, tag])
    return {"scheme_id": sid, "tag": tag, "theta": th, "cells": cells}


def perturb(th, rng):
    t = dict(th)
    t["lv"] = list(th["lv"])
    t.pop("pilot", None)
    for k in ("lp_c2", "lp_o1", "lp_o2"):
        t[k] = th[k] + rng.normal(0, 0.5)
    t["lv"] = [x + rng.normal(0, 0.3) for x in th["lv"]]
    for k in ("tau1", "tau2", "ratio1", "ratio2", "t_res", "t_crit", "target_burst"):
        t[k] = th[k] * math.exp(rng.normal(0, 0.35))
    return sim.clip_theta(t)


def climb_task(args):
    sid, th0, rounds, neighbours, draws = args
    rng = np.random.default_rng([sim.SEED, sid, 3])
    best_th = th0
    cells0 = sim.evaluate(th0, draws, [sid, 4, 0])
    best_score = worst(cells0, IN_SCOPE)[0]
    history = [{"round": 0, "score": best_score}]
    for r in range(1, rounds + 1):
        for k in range(neighbours):
            cand, why = sim.prepare(perturb(best_th, rng), rng)
            if cand is None:
                continue
            cells = sim.evaluate(cand, draws, [sid, 4, r * 100 + k])
            sc = worst(cells, IN_SCOPE)[0]
            if sc > best_score:
                best_th, best_score = cand, sc
        history.append({"round": r, "score": best_score})
    return {"scheme_id": sid, "theta": best_th, "history": history}


def slim(res):
    """Drop the full theta pilot arrays that are not needed in the report, keep what a reader needs."""
    return res


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--smoke", action="store_true")
    ap.add_argument("--procs", type=int, default=28)
    a = ap.parse_args()
    n_schemes, screen_d, confirm_d, top_k = N_SCHEMES, SCREEN_DRAWS, CONFIRM_DRAWS, TOP_K
    starts, rounds, neigh = CLIMB_STARTS, CLIMB_ROUNDS, CLIMB_NEIGHBOURS
    out_name = "search_output.json"
    if a.smoke:
        n_schemes, screen_d, confirm_d, top_k, starts, rounds, neigh = 6, 200, 400, 2, 1, 1, 2
        out_name = "search_output_smoke.json"
    t0 = time.time()
    out = {"label": "simulation output, T0, not read by an outside reader",
           "seed": sim.SEED, "settings": {"n_schemes": n_schemes, "screen_draws": screen_d,
                                          "confirm_draws": confirm_d, "top_k": top_k, "climb_starts": starts,
                                          "climb_rounds": rounds, "climb_neighbours": neigh,
                                          "n_bursts_per_patch": sim.N_BURSTS, "alpha": sim.rop.ALPHA}}
    with Pool(a.procs) as pool:
        # Phase A: random screen
        screened = pool.map(screen_task, [(i, screen_d) for i in range(n_schemes)], chunksize=1)
        acc = [s for s in screened if s["accepted"]]
        out["screen"] = {"n_attempted": n_schemes, "n_accepted": len(acc),
                         "rejected_reasons": [s["reasons"] for s in screened if not s["accepted"]][:20],
                         "seconds": round(time.time() - t0, 1)}
        print("screen done", len(acc), "accepted", round(time.time() - t0), "s", flush=True)
        scored = []
        for s in acc:
            w_in = worst(s["cells"], IN_SCOPE)
            w_sub = worst(s["cells"], SUB)
            scored.append((w_in[0], w_sub[0], s))
        out["screen"]["per_scheme"] = [
            {"scheme_id": s["scheme_id"], "worst_in_scope": w_in, "worst_sub": w_sub,
             "cells": {n: {k: c.get(k) for k in ("evaluable", "n_valid", "n_short", "false_alarm_calibrated",
                                                 "false_alarm_exponential_null", "mean_cv2")} for n, c in s["cells"].items()}}
            for w_in, w_sub, s in scored]
        # Phase B: confirm the top schemes at full draws
        top_in = sorted(scored, key=lambda x: -x[0])[:top_k]
        top_sub = sorted(scored, key=lambda x: -x[1])[:top_k]
        chosen = {}
        for _, _, s in top_in + top_sub:
            chosen[s["scheme_id"]] = s
        tasks = [(sid, s["theta"], confirm_d, 0) for sid, s in chosen.items()]
        confirmed = pool.map(confirm_task, tasks, chunksize=1)
        out["confirmed_random"] = confirmed
        print("confirm done", round(time.time() - t0), "s", flush=True)
        # Phase C: hill climb from the best in-scope starts, then confirm
        starts_list = [(s["scheme_id"], s["theta"], rounds, neigh, screen_d) for _, _, s in top_in[:starts]]
        climbed = pool.map(climb_task, starts_list, chunksize=1)
        out["climb"] = [{"scheme_id": c["scheme_id"], "history": c["history"]} for c in climbed]
        tasks = [(1000 + c["scheme_id"], c["theta"], confirm_d, 1) for c in climbed]
        out["confirmed_climbed"] = pool.map(confirm_task, tasks, chunksize=1)
        print("climb confirm done", round(time.time() - t0), "s", flush=True)
    # Summary
    allc = out["confirmed_random"] + out["confirmed_climbed"]
    rows = []
    for c in allc:
        for n, cell in c["cells"].items():
            if cell.get("evaluable"):
                rows.append({"scheme_id": c["scheme_id"], "tag": c["tag"], "cell": n,
                             "false_alarm_calibrated": cell["false_alarm_calibrated"],
                             "wilson95": cell["false_alarm_calibrated_wilson95"],
                             "false_alarm_exponential_null": cell["false_alarm_exponential_null"],
                             "n_valid": cell["n_valid"]})
    def top(names, k=5):
        r = sorted([x for x in rows if x["cell"] in names], key=lambda x: -x["false_alarm_calibrated"])
        return r[:k]
    p1 = [x for x in rows if x["cell"] in IN_SCOPE]
    p2 = [x for x in rows if x["cell"] in SUB]
    out["summary"] = {
        "n_confirmed_scheme_runs": len(allc),
        "P1_max_false_alarm_in_scope": max((x["false_alarm_calibrated"] for x in p1), default=None),
        "P1_cells_above_2pct": [x for x in p1 if x["false_alarm_calibrated"] > 0.02],
        "P1_top5": top(IN_SCOPE),
        "P2_max_false_alarm_nonoverlap": max((x["false_alarm_calibrated"] for x in p2), default=None),
        "P2_cells_above_2pct": len([x for x in p2 if x["false_alarm_calibrated"] > 0.02]),
        "P2_top5": top(SUB),
        "n_nonoverlap_cells_not_evaluable": sum(1 for c in allc for n, cell in c["cells"].items()
                                               if n in SUB and not cell.get("evaluable")),
        "seconds": round(time.time() - t0, 1)}
    with open(os.path.join(HERE, out_name), "w", encoding="utf-8", newline="\n") as f:
        json.dump(out, f, indent=1, default=float)
    print(json.dumps(out["summary"], indent=1, default=float))


if __name__ == "__main__":
    main()
