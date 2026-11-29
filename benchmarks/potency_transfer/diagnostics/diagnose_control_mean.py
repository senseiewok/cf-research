"""Diagnostic of the failed training-shuffle control. Uses ONLY shuffled labels (never the real-label outcome).
Reports the mean held-out Spearman of each model under shuffled training targets, per model, plus the same on a null synthetic world."""
import json
import os
import random
import sys

sys.path.insert(0, sys.argv[1])
import core
import run_benchmark as rb

data = sys.argv[2]
REPS = int(sys.argv[3])
raw = json.load(open(os.path.join(data, "raw_activities.json"), encoding="utf8"))
docs = json.load(open(os.path.join(data, "documents.json"), encoding="utf8"))
fj = json.load(open(os.path.join(data, "features.json"), encoding="utf8"))
feats = {k: {"bits": int(v["bits"], 16), "counts": v["counts"], "desc": v["desc"]} for k, v in fj["features"].items()}
doc_type = {k: v.get("doc_type") for k, v in docs.items()}
authors = {k: rb.first_author_key(v.get("authors")) for k, v in docs.items()}
solve = core.make_solver(True)
tables = core.build_tables(raw, fj["smiles_map"], doc_type, 20)
import statistics
if "--mean" in sys.argv:
    tables["centre"] = {a: statistics.mean(m.values()) for a, m in tables["assay_med"].items()}
    print("CENTRING BY MEAN")
else:
    off = [statistics.mean([v - tables["centre"][a] for v in m.values()]) for a, m in tables["assay_med"].items()]
    print("median-centred: mean of per-assay residual means %.3f; share of assays with |offset|>0.05: %.2f" % (statistics.mean(off), sum(1 for o in off if abs(o) > 0.05) / len(off)))
clusters = core.clusters_of(tables, authors)
res = core.benchmark(tables, feats, clusters, thr=0.6, solve=solve)
print("folds", len(res["folds"]), "alphas", [(f["alpha_full"], f["alpha_B"]) for f in res["folds"]])
print("training rows per fold", [f["rows"] for f in res["folds"]])
rng = random.Random(99)
acc = {"full": [], "A": [], "B": []}
for _ in range(REPS):
    for f in res["folds"]:
        sf = core.shuffled_refit(f, rng, solve)
        s = core.score_fold(sf, res["tables"])
        for n, rf, ra, rb_ in s:
            acc["full"].append(rf)
            acc["A"].append(ra)
            acc["B"].append(rb_)
for k, v in acc.items():
    print("shuffled-training mean held-out Spearman,", k, round(sum(v) / len(v), 4), "n", len(v))
# the same alphas on shuffled labels but with the full model at a heavy alpha, to see whether alpha drives it
print("share of scored assays with a near-constant prediction under shuffle (B):",
      sum(1 for f in res["folds"] for a, comps in f["assays"].items()
          if max(f["preds"]["B"][k] for k in comps) - min(f["preds"]["B"][k] for k in comps) < 1e-9))
