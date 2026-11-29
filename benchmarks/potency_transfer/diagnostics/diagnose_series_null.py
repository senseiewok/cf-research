"""Shuffled-label diagnostic on SYNTHETIC null worlds WITH chemical-series structure and skewed potencies.
Tests whether those two properties alone shift the training-shuffle control's null mean (the unproven reading)."""
import random, sys
sys.path.insert(0, sys.argv[1])
import core
solve = core.make_solver(True)

def world(seed, n_docs=14, per=24, families=3, skew=True):
    rng = random.Random(seed)
    nc, nd = 8, 3
    fam_bits = [[rng.random() < 0.05 for _ in range(2048)] for _ in range(families)]
    feats, acts, dtype = {}, [], {}
    uid = 0
    for d in range(n_docs):
        doc = "D%d" % d
        dtype[doc] = "PUBLICATION"
        fam = d % families
        series = [b if rng.random() < 0.85 else (not b) if rng.random() < 0.02 else b for b in fam_bits[fam]]
        for i in range(per):
            uid += 1
            bits = 0
            for b in range(2048):
                on = series[b] if rng.random() > 0.15 else (rng.random() < 0.02)
                if on:
                    bits |= 1 << b
            counts = [float(rng.randint(0, 3)) for _ in range(nc)]
            desc = [rng.gauss(0, 1) + fam * 0.5 for _ in range(nd)]
            feats["S%d" % uid] = {"bits": bits, "counts": counts, "desc": desc}
            y = 6.0 + (rng.expovariate(1.0) if skew else rng.gauss(0, 1)) * 1.2
            acts.append({"assay_chembl_id": "A%d" % d, "document_chembl_id": doc, "canonical_smiles": "S%d" % uid, "pchembl_value": y,
                         "standard_relation": "=", "potential_duplicate": 0, "assay_description": "CFTR potentiator"})
    return acts, {s: s for s in feats}, feats, dtype

print("train-shuffle control on null worlds WITH series structure and right-skewed potencies (no signal): mean shuffled difference A / B")
for skew in (True, False):
    for seed in (1, 2, 3):
        acts, comp, feats, dtype = world(seed, skew=skew)
        t = core.build_tables(acts, comp, dtype)
        cl = core.clusters_of(t, {})
        res = core.benchmark(t, feats, cl, thr=0.6, solve=solve)
        c = core.train_shuffle_control(res, solve, replicates=60)
        print(" skew=%-5s seed %d: %.3f / %.3f" % (skew, seed, c["mean_shuffled_difference"]["A"], c["mean_shuffled_difference"]["B"]))
