"""Core logic of the exploratory potency-transfer benchmark (standard library; numpy optional for the ridge).

Implements benchmarks/potency_transfer/done.md (and its clarification block). Compound features are
supplied by the caller, so the logic is testable on synthetic data without RDKit.

A feature record: {"bits": int bitmask (2048-bit Morgan on-bits), "counts": [256 floats], "desc": [7 floats]}.
"""
import itertools
import math
import random
import statistics
from collections import defaultdict

TAG_POTENTIATOR = ("potentiat", "gating", "temperature")
TAG_CORRECTOR = ("corrector", "rescue", "folding", "trafficking", "maturation")
TAG_INHIBITOR = ("inhibit", "block", "antagon")
MIN_RANGE = 1.0
REF_DOCS = 4
CONST_TOL = 1e-9
SEED = 20261129
ALPHAS = (0.01, 0.1, 1.0, 10.0, 100.0)
GAIN_MEAN, GAIN_FRAC, MARGIN = 0.12, 0.80, 0.05


# ------------------------------------------------------------------ pipeline

def tag_stratum(desc):
    if not desc or not desc.strip():
        return "no description"
    t = desc.lower()
    if any(k in t for k in TAG_POTENTIATOR):
        return "potentiator"
    if any(k in t for k in TAG_CORRECTOR):
        return "corrector"
    if any(k in t for k in TAG_INHIBITOR):
        return "inhibitor"
    return "other"


def build_tables(acts, comp_of, doc_type, min_compounds=20):
    """Steps 1 to 5. acts: raw activity dicts; comp_of: smiles -> standardised key (or None);
    doc_type: document id -> doc_type. Returns a dict of tables and the counts used in the report."""
    counts = {"activities": len(acts)}
    rows = []
    for r in acts:
        v = r.get("pchembl_value")
        if v in (None, "") or r.get("standard_relation") != "=" or str(r.get("potential_duplicate")) in ("1", "True", "true"):
            continue
        key = comp_of.get(r.get("canonical_smiles") or "")
        if not key:
            counts["dropped_unparsable_structure"] = counts.get("dropped_unparsable_structure", 0) + 1
            continue
        rows.append((r["assay_chembl_id"], r["document_chembl_id"], key, float(v), r.get("assay_description")))
    counts["rows_after_step1"] = len(rows)
    tags = {}
    for a, d, k, v, desc in rows:
        tags.setdefault(a, tag_stratum(desc))
    inhib = {a for a, t in tags.items() if t == "inhibitor"}
    counts["inhibitor_assays_excluded"] = len(inhib)
    rows = [r for r in rows if r[0] not in inhib]
    docs_of_comp = defaultdict(set)
    for a, d, k, v, _ in rows:
        docs_of_comp[k].add(d)
    refs = {k for k, ds in docs_of_comp.items() if len(ds) >= REF_DOCS}
    counts["reference_compounds_removed"] = len(refs)
    rows = [r for r in rows if r[2] not in refs]
    by_assay = defaultdict(lambda: defaultdict(list))
    assay_doc = {}
    for a, d, k, v, _ in rows:
        by_assay[a][k].append(v)
        assay_doc[a] = d
    assay_med = {a: {k: statistics.median(vs) for k, vs in cs.items()} for a, cs in by_assay.items()}
    centre = {a: statistics.median(list(m.values())) for a, m in assay_med.items()}
    qualifying = {}
    for a, m in assay_med.items():
        vals = list(m.values())
        if len(vals) >= min_compounds and (max(vals) - min(vals)) >= MIN_RANGE - 1e-9 and doc_type.get(assay_doc[a]) == "PUBLICATION":
            qualifying[a] = True
    unit_docs = sorted({assay_doc[a] for a in qualifying})
    counts.update({"assays_after_step4": len(assay_med), "qualifying_assays": len(qualifying), "unit_documents": len(unit_docs)})
    return {"assay_med": assay_med, "assay_doc": assay_doc, "centre": centre, "qualifying": qualifying,
            "unit_docs": unit_docs, "counts": counts, "tags": {a: tags[a] for a in assay_med}}


def clusters_of(tables, doc_authors):
    """Step 6: connected components of unit documents. doc_authors: doc id -> first-author key or None."""
    docs = tables["unit_docs"]
    comps = defaultdict(set)
    for a, m in tables["assay_med"].items():
        comps[tables["assay_doc"][a]].update(m.keys())
    parent = {d: d for d in docs}

    def find(x):
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x
    for d1, d2 in itertools.combinations(docs, 2):
        c1, c2 = comps[d1], comps[d2]
        if not c1 or not c2:
            continue
        shared = len(c1 & c2)
        a1, a2 = doc_authors.get(d1), doc_authors.get(d2)
        edge = (a1 and a2 and a1 == a2 and shared >= 1) or (shared >= 5 and 2 * shared >= min(len(c1), len(c2)))
        if edge:
            parent[find(d1)] = find(d2)
    groups = defaultdict(list)
    for d in docs:
        groups[find(d)].append(d)
    return [sorted(g) for g in sorted(groups.values(), key=lambda g: g[0])]


def independence(tables, clusters):
    n_assays = len(tables["qualifying"])
    per = []
    for c in clusters:
        per.append(sum(1 for a in tables["qualifying"] if tables["assay_doc"][a] in c))
    sizes = sorted(per, reverse=True)
    void = len(clusters) < 10 or (n_assays and sizes[0] > 0.4 * n_assays)
    return {"n_clusters": len(clusters), "assays_per_cluster": sizes, "largest_share": (sizes[0] / n_assays) if n_assays else None, "void": bool(void)}


# ---------------------------------------------------------------- statistics

def ranks(xs):
    order = sorted(range(len(xs)), key=lambda i: xs[i])
    r = [0.0] * len(xs)
    i = 0
    while i < len(xs):
        j = i
        while j + 1 < len(xs) and xs[order[j + 1]] == xs[order[i]]:
            j += 1
        for k in range(i, j + 1):
            r[order[k]] = (i + j) / 2.0 + 1.0
        i = j + 1
    return r


def spearman(pred, truth):
    if max(pred) - min(pred) < CONST_TOL:
        return 0.0
    rp, rt = ranks(list(pred)), ranks(list(truth))
    mp, mt = sum(rp) / len(rp), sum(rt) / len(rt)
    num = sum((a - mp) * (b - mt) for a, b in zip(rp, rt))
    den = math.sqrt(sum((a - mp) ** 2 for a in rp) * sum((b - mt) ** 2 for b in rt))
    return num / den if den else 0.0


def cluster_diff(assay_scores, base):
    """assay_scores: list of (n, rho_full, rho_A, rho_B) -> weighted difference full - base ('A' or 'B')."""
    idx = 2 if base == "A" else 3
    w = [max(n - 3, 0) for n, *_ in assay_scores]
    if not sum(w):
        w = [1] * len(assay_scores)
    return sum(wi * (s[1] - s[idx]) for wi, s in zip(w, assay_scores)) / sum(w)


def sign_flip_p(diffs, shift=MARGIN, flips=20000, rng=None):
    """One-sided: H0 centre <= shift. Exact when 2^n <= 2^18, else Monte Carlo."""
    x = [d - shift for d in diffs]
    obs = sum(x)
    n = len(x)
    if n <= 18:
        cnt = 0
        for mask in range(1 << n):
            s = 0.0
            for i, v in enumerate(x):
                s += v if (mask >> i) & 1 else -v
            if s >= obs - 1e-12:
                cnt += 1
        return cnt / (1 << n)
    rng = rng or random.Random(SEED)
    cnt = sum(1 for _ in range(flips) if sum(v if rng.random() < 0.5 else -v for v in x) >= obs - 1e-12)
    return (cnt + 1) / (flips + 1)


def wilcoxon_p(diffs, shift=MARGIN):
    """One-sided exact signed-rank p for H0: median <= shift (ties by average rank; DP over doubled ranks)."""
    x = [d - shift for d in diffs if abs(d - shift) > 1e-12]
    if not x:
        return 1.0
    r = ranks([abs(v) for v in x])
    t2 = [int(round(2 * v)) for v in r]
    obs = sum(t for t, v in zip(t2, x) if v > 0)
    total = sum(t2)
    ways = defaultdict(int)
    ways[0] = 1
    for t in t2:
        nxt = defaultdict(int)
        for s, c in ways.items():
            nxt[s] += c
            nxt[s + t] += c
        ways = nxt
    return sum(c for s, c in ways.items() if s >= obs) / float(1 << len(x))


def bootstrap_interval(diffs, resamples=10000, seed=SEED):
    rng = random.Random(seed)
    n = len(diffs)
    means = sorted(sum(diffs[rng.randrange(n)] for _ in range(n)) / n for _ in range(resamples))
    return means[int(0.05 * resamples)], means[int(0.95 * resamples) - 1]


def outcome_rule(d_by_base):
    """d_by_base: {'A': [cluster diffs], 'B': [...]}. Returns (label, per-baseline detail)."""
    detail = {}
    gain_all, worse = True, []
    for b, ds in d_by_base.items():
        m = sum(ds) / len(ds)
        frac_up = sum(1 for d in ds if d > MARGIN) / len(ds)
        frac_dn = sum(1 for d in ds if d < 0) / len(ds)
        gain = m >= GAIN_MEAN and frac_up >= GAIN_FRAC
        is_worse = m < -MARGIN and frac_dn >= GAIN_FRAC
        detail[b] = {"mean": m, "frac_above_margin": frac_up, "frac_below_zero": frac_dn, "gain": gain, "worse": is_worse}
        gain_all = gain_all and gain
        if is_worse:
            worse.append(b)
    if gain_all:
        return "directional gain", detail
    if worse and len(worse) == len(d_by_base):
        return "detectably worse than both baselines", detail
    if worse:
        return "no clear difference (detectably worse than baseline %s)" % ",".join(worse), detail
    return "no clear difference", detail


# ------------------------------------------------------------------- models

def tanimoto(a, b):
    inter = (a & b).bit_count()
    union = a.bit_count() + b.bit_count() - inter
    return inter / union if union else 0.0


def cholesky_solve(A, b):
    """Solve A x = b for symmetric positive definite A (stdlib, the independent reference solver)."""
    n = len(A)
    L = [[0.0] * n for _ in range(n)]
    for i in range(n):
        for j in range(i + 1):
            s = sum(L[i][k] * L[j][k] for k in range(j))
            if i == j:
                L[i][j] = math.sqrt(max(A[i][i] - s, 1e-18))
            else:
                L[i][j] = (A[i][j] - s) / L[j][j]
    y = [0.0] * n
    for i in range(n):
        y[i] = (b[i] - sum(L[i][k] * y[k] for k in range(i))) / L[i][i]
    x = [0.0] * n
    for i in reversed(range(n)):
        x[i] = (y[i] - sum(L[k][i] * x[k] for k in range(i + 1, n))) / L[i][i]
    return x


def make_solver(prefer_numpy=True):
    if prefer_numpy:
        try:
            import numpy as np

            def solve(A, b):
                return list(np.linalg.solve(np.array(A), np.array(b)))
            return solve
        except ImportError:
            pass
    return cholesky_solve


def standardise(train_X, other_X):
    cols = list(zip(*train_X))
    keep, mu, sd = [], [], []
    for j, c in enumerate(cols):
        m = sum(c) / len(c)
        s = math.sqrt(sum((v - m) ** 2 for v in c) / len(c))
        if s > 1e-12:
            keep.append(j)
            mu.append(m)
            sd.append(s)

    def tf(X):
        return [[(r[j] - m) / s for j, m, s in zip(keep, mu, sd)] for r in X]
    return tf(train_X), [tf(X) for X in other_X]


def ridge_fit(X, y, alpha, solve):
    n, p = len(X), len(X[0]) if X else 0
    my = sum(y) / n
    yc = [v - my for v in y]
    A = [[0.0] * p for _ in range(p)]
    for r in X:
        for i in range(p):
            ri = r[i]
            if ri:
                Ai = A[i]
                for j in range(i, p):
                    Ai[j] += ri * r[j]
    for i in range(p):
        for j in range(i):
            A[i][j] = A[j][i]
        A[i][i] += alpha
    b = [sum(X[k][i] * yc[k] for k in range(n)) for i in range(p)]
    w = solve(A, b)
    return w, my


def ridge_predict(model, X):
    w, my = model
    return [my + sum(a * b for a, b in zip(w, r)) for r in X]


def choose_alpha(X, y, groups, solve, alphas=ALPHAS):
    """Inner cross-validation grouped by cluster/document: min MSE; ties to the larger alpha."""
    gs = sorted(set(groups))
    k = min(5, len(gs))
    if k < 2:
        return alphas[-1]
    rng = random.Random(SEED)
    order = gs[:]
    rng.shuffle(order)
    fold_of = {g: i % k for i, g in enumerate(order)}
    best, best_mse = None, None
    for alpha in alphas:
        se, cnt = 0.0, 0
        for f in range(k):
            tr = [i for i, g in enumerate(groups) if fold_of[g] != f]
            te = [i for i, g in enumerate(groups) if fold_of[g] == f]
            if not tr or not te:
                continue
            Xtr, (Xte,) = standardise([X[i] for i in tr], [[X[i] for i in te]])
            m = ridge_fit(Xtr, [y[i] for i in tr], alpha, solve)
            pr = ridge_predict(m, Xte)
            se += sum((p - y[i]) ** 2 for p, i in zip(pr, te))
            cnt += len(te)
        mse = se / cnt if cnt else float("inf")
        if best_mse is None or mse < best_mse - 1e-12 or abs(mse - best_mse) <= 1e-12:
            best, best_mse = alpha, mse
    return best


def run_fold(tables, feats, cluster_docs, thr, solve, fixed_alpha=None):
    """One leave-one-cluster-out fold. Returns per-scored-assay results, or None if the fold has too few rows."""
    am, ad = tables["assay_med"], tables["assay_doc"]
    score_assays = sorted(a for a in tables["qualifying"] if ad[a] in cluster_docs)
    score_comps = sorted({k for a in score_assays for k in am[a]})
    if not score_comps:
        return None
    score_bits = [feats[k]["bits"] for k in score_comps]
    # training rows: all assays of documents not in the held-out cluster, with at least 3 compounds
    rows = []
    for a, m in am.items():
        if ad[a] in cluster_docs or len(m) < 3:
            continue
        for k, v in m.items():
            rows.append((a, ad[a], k, v - tables["centre"][a]))
    score_set = set(score_comps)
    train_comps = sorted({r[2] for r in rows})
    identical = sum(1 for k in train_comps if k in score_set)
    drop = set(k for k in train_comps if k in score_set)
    if thr is not None:
        for k in train_comps:
            if k in drop:
                continue
            b = feats[k]["bits"]
            if any(tanimoto(b, sb) >= thr for sb in score_bits):
                drop.add(k)
    rows = [r for r in rows if r[2] not in drop]
    if len(rows) < 50:
        return {"excluded": True, "rows": len(rows)}
    groups = [r[1] if r[1] not in tables.get("doc_cluster", {}) else tables["doc_cluster"][r[1]] for r in rows]
    y = [r[3] for r in rows]
    Xfull = [feats[r[2]]["counts"] + feats[r[2]]["desc"] for r in rows]
    Xdesc = [feats[r[2]]["desc"] for r in rows]
    Sfull = [feats[k]["counts"] + feats[k]["desc"] for k in score_comps]
    Sdesc = [feats[k]["desc"] for k in score_comps]
    out = {"excluded": False, "rows": len(rows), "identical_dropped": identical, "dropped_total": len(drop), "score_comps": score_comps}
    preds = {}
    for name, X, S in (("full", Xfull, Sfull), ("B", Xdesc, Sdesc)):
        alpha = (fixed_alpha[name] if isinstance(fixed_alpha, dict) else fixed_alpha) if fixed_alpha is not None else choose_alpha(X, y, groups, solve)
        Xs, (Ss,) = standardise(X, [S])
        model = ridge_fit(Xs, y, alpha, solve)
        preds[name] = dict(zip(score_comps, ridge_predict(model, Ss)))
        out["alpha_" + name] = alpha
    # 5-NN regressor over unique training compounds (mean centred target per compound)
    per_comp = defaultdict(list)
    for r, yy in zip(rows, y):
        per_comp[r[2]].append(yy)
    tc = sorted(per_comp)
    tmean = [sum(per_comp[k]) / len(per_comp[k]) for k in tc]
    tbits = [feats[k]["bits"] for k in tc]
    k5 = min(5, len(tc))
    nn_idx = {}
    preds["A"] = {}
    for sk in score_comps:
        sb = feats[sk]["bits"]
        sims = sorted(((-tanimoto(sb, tb), j) for j, tb in enumerate(tbits)))[:k5]
        nn_idx[sk] = [j for _, j in sims]
        preds["A"][sk] = sum(tmean[j] for j in nn_idx[sk]) / k5
    out["preds"], out["nn_idx"], out["train_mean"] = preds, nn_idx, tmean
    out["assays"] = {a: sorted(am[a]) for a in score_assays}
    out["ctx"] = {"rows": rows, "y": y, "Xfull": Xfull, "Xdesc": Xdesc, "Sfull": Sfull, "Sdesc": Sdesc, "score_comps": score_comps,
                  "tc": tc, "nn_idx": nn_idx, "k5": k5}
    return out


def shuffled_refit(fold, rng, solve):
    """Control: shuffle training targets within each training assay and refit at the fold's chosen alphas.
    Reuses the cached neighbours and matrices; returns a fold-like dict whose preds can be scored."""
    c = fold["ctx"]
    y = list(c["y"])
    by = defaultdict(list)
    for i, r in enumerate(c["rows"]):
        by[r[0]].append(i)
    for idx in by.values():
        vals = [y[i] for i in idx]
        rng.shuffle(vals)
        for i, v in zip(idx, vals):
            y[i] = v
    preds = {}
    for name, X, S in (("full", c["Xfull"], c["Sfull"]), ("B", c["Xdesc"], c["Sdesc"])):
        Xs, (Ss,) = standardise(X, [S])
        model = ridge_fit(Xs, y, fold["alpha_" + name], solve)
        preds[name] = dict(zip(c["score_comps"], ridge_predict(model, Ss)))
    per_comp = defaultdict(list)
    for r, yy in zip(c["rows"], y):
        per_comp[r[2]].append(yy)
    tmean = [sum(per_comp[k]) / len(per_comp[k]) for k in c["tc"]]
    preds["A"] = {sk: sum(tmean[j] for j in c["nn_idx"][sk]) / c["k5"] for sk in c["score_comps"]}
    return {"assays": fold["assays"], "preds": preds}


def score_fold(fold, tables, truth_override=None):
    """Per-assay (n, rho_full, rho_A, rho_B), from stored predictions; truth_override maps assay -> {comp: value}."""
    res = []
    for a, comps in fold["assays"].items():
        truth_map = (truth_override or {}).get(a) or tables["assay_med"][a]
        t = [truth_map[k] for k in comps]
        res.append((len(comps),) + tuple(spearman([fold["preds"][m][k] for k in comps], t) for m in ("full", "A", "B")))
    return res


def count_zero_scores(folds):
    z = {"full": 0, "A": 0, "B": 0}
    for f in folds:
        for a, comps in f["assays"].items():
            for m in z:
                p = [f["preds"][m][k] for k in comps]
                if max(p) - min(p) < CONST_TOL:
                    z[m] += 1
    return z


def benchmark(tables, feats, clusters, thr=0.6, solve=None, fixed_alpha=None, doc_cluster=None):
    """Leave-one-cluster-out over all clusters. Returns per-cluster differences and the folds."""
    solve = solve or make_solver()
    tables = dict(tables)
    tables["doc_cluster"] = doc_cluster or {d: "C%d" % i for i, c in enumerate(clusters) for d in c}
    folds, excluded = [], 0
    cdiff = {"A": [], "B": []}
    used = []
    for i, c in enumerate(clusters):
        f = run_fold(tables, feats, set(c), thr, solve, fixed_alpha)
        if f is None or f.get("excluded"):
            excluded += 1
            continue
        s = score_fold(f, tables)
        cdiff["A"].append(cluster_diff(s, "A"))
        cdiff["B"].append(cluster_diff(s, "B"))
        folds.append(f)
        used.append(i)
    return {"cdiff": cdiff, "folds": folds, "excluded_clusters": excluded, "used": used, "tables": tables}


def held_out_shuffle_control(res, replicates=1000, seed=SEED):
    """Shuffle held-out potencies within each assay; apply the outcome rule to each replicate."""
    rng = random.Random(seed)
    tables = res["tables"]
    n_gain, means = 0, {"A": 0.0, "B": 0.0}
    for _ in range(replicates):
        cd = {"A": [], "B": []}
        for f in res["folds"]:
            override = {}
            for a, comps in f["assays"].items():
                vals = [tables["assay_med"][a][k] for k in comps]
                rng.shuffle(vals)
                override[a] = dict(zip(comps, vals))
            s = score_fold(f, tables, override)
            cd["A"].append(cluster_diff(s, "A"))
            cd["B"].append(cluster_diff(s, "B"))
        label, _ = outcome_rule(cd)
        n_gain += label == "directional gain"
        for b in means:
            means[b] += sum(cd[b]) / len(cd[b])
    return {"replicates": replicates, "false_positive_rate": n_gain / replicates, "mean_shuffled_difference": {b: v / replicates for b, v in means.items()}}


def train_shuffle_control(res, solve, replicates=200, seed=SEED):
    """Second negative control: shuffle training targets within each training assay (training-side leakage and bias)."""
    rng = random.Random(seed)
    tables = res["tables"]
    n_gain, means = 0, {"A": 0.0, "B": 0.0}
    for _ in range(replicates):
        cd = {"A": [], "B": []}
        for f in res["folds"]:
            s = score_fold(shuffled_refit(f, rng, solve), tables)
            cd["A"].append(cluster_diff(s, "A"))
            cd["B"].append(cluster_diff(s, "B"))
        label, _ = outcome_rule(cd)
        n_gain += label == "directional gain"
        for b in means:
            means[b] += sum(cd[b]) / len(cd[b])
    return {"replicates": replicates, "false_positive_rate": n_gain / replicates, "mean_shuffled_difference": {b: v / replicates for b, v in means.items()}}


def control_passes(ctl, allowance=0.07, tol=0.02):
    return ctl["false_positive_rate"] <= allowance and all(abs(v) <= tol for v in ctl["mean_shuffled_difference"].values())
