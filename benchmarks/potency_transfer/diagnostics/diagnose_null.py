import sys, random
sys.path.insert(0, sys.argv[1])
import core, test_core
solve = core.make_solver(True)
print("train-shuffle control on SYNTHETIC NULL worlds (no signal anywhere): mean shuffled difference should be ~0 if the pipeline is unbiased")
for seed in (1, 2, 3, 4):
    acts, comp, feats, dtype, authors = test_core.synthetic_world(signal="none", seed=seed, n_docs=14, per=24)
    t = core.build_tables(acts, comp, dtype)
    cl = core.clusters_of(t, {})
    res = core.benchmark(t, feats, cl, thr=0.6, solve=solve)
    c = core.train_shuffle_control(res, solve, replicates=60)
    h = core.held_out_shuffle_control(res, replicates=200)
    print(" seed", seed, "train-shuffle mean diff A/B: %.3f %.3f  fp %.2f | held-out shuffle mean diff A/B: %.3f %.3f  fp %.2f" % (
        c["mean_shuffled_difference"]["A"], c["mean_shuffled_difference"]["B"], c["false_positive_rate"],
        h["mean_shuffled_difference"]["A"], h["mean_shuffled_difference"]["B"], h["false_positive_rate"]))
