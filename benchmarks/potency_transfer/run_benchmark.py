"""Run the exploratory potency-transfer benchmark (done.md). One look; nothing is tuned after the outcome.

Usage: <python with numpy> run_benchmark.py --data <folder with raw files, documents.json, features.json> --out <results folder>
Writes results.json (counts, cluster histogram, controls, outcome, sensitivities). Controls and the
independence check run before the outcome is reported; either can void the run.
"""
import hashlib
import json
import os
import random
import sys

import core

HERE = os.path.dirname(os.path.abspath(__file__))


def arg(name):
    return sys.argv[sys.argv.index(name) + 1]


def first_author_key(authors):
    """Case-insensitive surname plus first initial of the first author in ChEMBL's 'Surname I, Surname I' string."""
    if not authors:
        return None
    first = authors.split(",")[0].strip().upper().replace(".", "")
    parts = first.split()
    if not parts:
        return None
    return parts[0] + ((" " + parts[1][0]) if len(parts) > 1 and parts[1] else "")


def positive_control(tables, feats, seed=core.SEED):
    """Reported only: within each unit document's qualifying assays, random 5-fold CV of the 5-NN regressor."""
    rng = random.Random(seed)
    rhos = []
    for a in sorted(tables["qualifying"]):
        comps = sorted(tables["assay_med"][a])
        order = comps[:]
        rng.shuffle(order)
        fold_of = {k: i % 5 for i, k in enumerate(order)}
        preds = {}
        for f in range(5):
            tr = [k for k in comps if fold_of[k] != f]
            te = [k for k in comps if fold_of[k] == f]
            for k in te:
                sims = sorted(((-core.tanimoto(feats[k]["bits"], feats[t]["bits"]), t) for t in tr))[:5]
                preds[k] = sum(tables["assay_med"][a][t] for _, t in sims) / len(sims)
        rhos.append(core.spearman([preds[k] for k in comps], [tables["assay_med"][a][k] for k in comps]))
    return {"assays": len(rhos), "mean_spearman": sum(rhos) / len(rhos) if rhos else None}


def one_run(raw, docs, smiles_map, feats, doc_type, authors, min_compounds, thr, solve, fixed_alpha=None):
    tables = core.build_tables(raw, smiles_map, doc_type, min_compounds)
    clusters = core.clusters_of(tables, authors)
    ind = core.independence(tables, clusters)
    out = {"min_compounds": min_compounds, "tanimoto_drop": thr, "fixed_alpha": fixed_alpha, "counts": tables["counts"], "independence": ind}
    if ind["void"]:
        out["label"] = "void"
        return out, None, tables
    res = core.benchmark(tables, feats, clusters, thr=thr, solve=solve, fixed_alpha=fixed_alpha)
    total = len(clusters)
    out["clusters_excluded_for_small_training_set"] = res["excluded_clusters"]
    if res["excluded_clusters"] > 0.2 * total or not res["folds"]:
        out["label"] = "void"
        out["reason"] = "more than 20% of clusters excluded for a small training set"
        return out, None, tables
    label, detail = core.outcome_rule(res["cdiff"])
    out["label"], out["detail"] = label, detail
    return out, res, tables


def main():
    data, outdir = arg("--data"), arg("--out")
    os.makedirs(outdir, exist_ok=True)
    raw = json.load(open(os.path.join(data, "raw_activities.json"), encoding="utf8"))
    docs = json.load(open(os.path.join(data, "documents.json"), encoding="utf8"))
    fj = json.load(open(os.path.join(data, "features.json"), encoding="utf8"))
    feats = {k: {"bits": int(v["bits"], 16), "counts": v["counts"], "desc": v["desc"]} for k, v in fj["features"].items()}
    doc_type = {k: v.get("doc_type") for k, v in docs.items()}
    authors = {k: first_author_key(v.get("authors")) for k, v in docs.items()}
    solve = core.make_solver(True)
    res_all = {"rdkit": fj["rdkit"], "ridge_solver": "numpy" if solve is not core.cholesky_solve else "stdlib cholesky",
               "script_sha256": {n: hashlib.sha256(open(os.path.join(HERE, n), "rb").read()).hexdigest() for n in ("core.py", "run_benchmark.py")},
               "raw_activities_sha256": hashlib.sha256(open(os.path.join(data, "raw_activities.json"), "rb").read()).hexdigest(),
               "features_sha256": hashlib.sha256(open(os.path.join(data, "features.json"), "rb").read()).hexdigest()}
    primary, res, tables = one_run(raw, docs, fj["smiles_map"], feats, doc_type, authors, 20, 0.6, solve)
    # the cluster histogram and the independence check come before any outcome is reported
    clusters = core.clusters_of(tables, authors)
    res_all["cluster_histogram"] = primary["independence"]
    res_all["clusters"] = [list(c) for c in clusters]
    res_all["primary"] = {k: v for k, v in primary.items() if k != "detail"}
    if res is None:
        res_all["outcome"] = "could_not_test: " + (primary.get("reason") or "independence check failed")
        json.dump(res_all, open(os.path.join(outdir, "results.json"), "w", encoding="utf8"), indent=1)
        print(res_all["outcome"])
        return
    # controls (before the outcome is read)
    c1 = core.held_out_shuffle_control(res, replicates=1000)
    c2 = core.train_shuffle_control(res, solve, replicates=200)
    res_all["controls"] = {"held_out_shuffle": c1, "train_shuffle": c2, "held_out_shuffle_passes": core.control_passes(c1),
                           "train_shuffle_passes": core.control_passes(c2), "positive_control_5nn_within_document": positive_control(tables, feats)}
    if not (res_all["controls"]["held_out_shuffle_passes"] and res_all["controls"]["train_shuffle_passes"]):
        res_all["outcome"] = "could_not_test: a negative control failed"
        json.dump(res_all, open(os.path.join(outdir, "results.json"), "w", encoding="utf8"), indent=1)
        print(res_all["outcome"])
        return
    cd = res["cdiff"]
    rob = {}
    for b in ("A", "B"):
        lo, hi = core.bootstrap_interval(cd[b])
        rob[b] = {"mean": sum(cd[b]) / len(cd[b]), "frac_above_margin": sum(1 for d in cd[b] if d > core.MARGIN) / len(cd[b]),
                  "interval90": [lo, hi], "sign_flip_p_shifted": core.sign_flip_p(cd[b]), "wilcoxon_p_shifted": core.wilcoxon_p(cd[b]),
                  "cluster_differences": [round(d, 4) for d in cd[b]]}
    res_all.update({"outcome": primary["label"], "per_baseline": rob, "detail": primary["detail"],
                    "zero_score_assays": core.count_zero_scores(res["folds"]),
                    "identical_compounds_dropped_per_fold": [f["identical_dropped"] for f in res["folds"]],
                    "training_rows_per_fold": [f["rows"] for f in res["folds"]],
                    "alphas": [{"full": f["alpha_full"], "B": f["alpha_B"]} for f in res["folds"]]})
    sens = {}
    for thr in (0.5, 0.7, None):
        s, _, _ = one_run(raw, docs, fj["smiles_map"], feats, doc_type, authors, 20, thr, solve)
        sens["tanimoto_drop_%s" % ("none" if thr is None else thr)] = s["label"]
    for al in core.ALPHAS:
        s, _, _ = one_run(raw, docs, fj["smiles_map"], feats, doc_type, authors, 20, 0.6, solve, fixed_alpha=al)
        sens["alpha_%s" % al] = s["label"]
    s12, _, _ = one_run(raw, docs, fj["smiles_map"], feats, doc_type, authors, 12, 0.6, solve)
    sens["floor_12_compounds"] = s12["label"]
    res_all["sensitivities"] = sens
    res_all["fragile"] = any(v != primary["label"] for v in sens.values())
    json.dump(res_all, open(os.path.join(outdir, "results.json"), "w", encoding="utf8"), indent=1)
    print(json.dumps({k: res_all[k] for k in ("outcome", "fragile", "sensitivities")}, indent=1))


if __name__ == "__main__":
    main()
