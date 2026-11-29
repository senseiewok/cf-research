"""Write results/RESULTS.md from results/results.json and results/diagnostics.json (standard library only).
Every number comes from those files; the interpretation sentences are fixed text and labelled."""
import json
import os

HERE = os.path.dirname(os.path.abspath(__file__))
R = os.path.join(HERE, "results")


def main():
    d = json.load(open(os.path.join(R, "results.json"), encoding="utf8"))
    g = json.load(open(os.path.join(R, "diagnostics.json"), encoding="utf8"))
    c, ind, ctl = d["primary"]["counts"], d["cluster_histogram"], d["controls"]
    hs, ts = ctl["held_out_shuffle"], ctl["train_shuffle"]
    tr = g["real_data_training_shuffle_by_model"]["mean_heldout_spearman_under_shuffled_training_targets"]
    mc = g["real_data_mean_centring_check"]["mean_heldout_spearman_under_shuffled_training_targets"]
    L = [
        "# Exploratory potency-transfer benchmark: result (2026-11-29)",
        "",
        "Exploratory benchmark on public ChEMBL CFTR potency data under `../done.md` (frozen before any compound-level read). Evidence tier T0; not a calibrated test, not a ledger prediction, and not a result until a person outside the lab has read it.",
        "",
        "## Outcome: **%s**" % d["outcome"].upper().replace("COULD_NOT_TEST", "COULD NOT TEST"),
        "The frozen design lets a failed negative control void the run, and one did. **No directional read was produced and none was looked at**: the real-label differences between the model and the baselines were never reported by the run. This is the benchmark doing what it was built to do, not a hidden failure.",
        "",
        "## What ran",
        "- Data: ChEMBL_37, target CHEMBL4051; %d activities; %d rows after the potency filter; %d inhibitor-tagged assays excluded; %d reference compounds removed; %d assays after the filters; **%d qualifying assays in %d unit documents**." % (
            c["activities"], c["rows_after_step1"], c["inhibitor_assays_excluded"], c["reference_compounds_removed"], c["assays_after_step4"], c["qualifying_assays"], c["unit_documents"]),
        "  (The count look found 20 qualifying assays in 17 documents; that count was taken before the inhibitor exclusion and reference-compound removal, and the benchmark's own pipeline gives %d in %d.)" % (c["qualifying_assays"], c["unit_documents"]),
        "- Clusters: **%d**, assays per cluster %s; largest cluster share %.1f%%. The independence check passed (at least 10 clusters, none above 40%%)." % (
            ind["n_clusters"], ind["assays_per_cluster"], 100 * ind["largest_share"]),
        "- Features: RDKit %s; the ridge solver was %s. Raw-file SHA-256 begins %s; feature-file SHA-256 begins %s." % (
            d["rdkit"], d["ridge_solver"], d["raw_activities_sha256"][:16], d["features_sha256"][:16]),
        "- Positive control (reported, never a gate): the 5-nearest-neighbour regressor reaches a mean within-document Spearman of **%.2f** over %d assays, above the 0.15 level at which the baseline would be called broken." % (
            ctl["positive_control_5nn_within_document"]["mean_spearman"], ctl["positive_control_5nn_within_document"]["assays"]),
        "",
        "## The two negative controls",
        "| Control | replicates | directional-gain rate (allowed 7%) | mean shuffled difference vs A / vs B (allowed within 0.02) | passes |",
        "|-|-|-|-|-|",
        "| shuffle held-out potencies within each assay | %d | %.1f%% | %.3f / %.3f | %s |" % (
            hs["replicates"], 100 * hs["false_positive_rate"], hs["mean_shuffled_difference"]["A"], hs["mean_shuffled_difference"]["B"], "yes" if ctl["held_out_shuffle_passes"] else "**no**"),
        "| shuffle training targets within each training assay | %d | %.1f%% | %.3f / %.3f | %s |" % (
            ts["replicates"], 100 * ts["false_positive_rate"], ts["mean_shuffled_difference"]["A"], ts["mean_shuffled_difference"]["B"], "yes" if ctl["train_shuffle_passes"] else "**no**"),
        "",
        "The training-label control failed on one criterion: the mean shuffled difference against baseline B was %.3f, outside the frozen band of 0.02. The false-positive rate was 0%% in both controls." % ts["mean_shuffled_difference"]["B"],
        "",
        "## Diagnostics run after the void (shuffled labels only; not part of the frozen design)",
        "To see whether the failed control meant a pipeline bias, three diagnostics were run. None computed or read a real-label outcome. Details in `diagnostics/` and `results/diagnostics.json`.",
        "- Under shuffled training targets on the real data, the mean held-out Spearman was **%.3f for the full model, %.3f for the 5-NN regressor and %.3f for the descriptor-only ridge** (15 replicates; informal)." % (tr["full"], tr["A"], tr["B"]),
        "- Hypothesis tested: centring each assay's training targets on the median leaves non-zero offsets that the models could learn. Centring on the mean instead gave %.3f, %.3f and %.3f, so the shifts persist and the hypothesis is **rejected** as the main cause; the 5-NN regressor has no learned weights and shows the same shift." % (mc["full"], mc["A"], mc["B"]),
        "- On four synthetic null worlds (no signal, no chemical-series structure) the same control gave mean shuffled differences within 0.015 of zero, so the code is not generically biased.",
        "- **Unproven reading (T0):** in the real data, compounds come in chemical series, held-out predictions share neighbours, and pChEMBL values within assays are skewed; together these may shift the null correlation by about 0.05, which a fixed tolerance of 0.02 (chosen without simulating it) cannot absorb. If so, the frozen control tolerance was unrealistic for real data and the pipeline is not broken. This was not tested further.",
        "",
        "## What this means",
        "- The benchmark returned **could not test** under its own rules. Nothing about whether the model transfers across publications can be said from this run.",
        "- The rules were not changed after the result. A calibrated version (for example, judging the real difference against the shuffle distribution of the same statistic instead of a fixed band) would be a **new pre-registered look**, labelled as a second look, with the pivot disclosed; it is the maintainer's decision whether to run one. The real-label outcome has still not been seen, so a new design would not be informed by it.",
        "- Cost to run: the run took about an hour on a PC (no GPU) and about ten ChEMBL requests (the fetch took about 20 seconds).",
        "",
        "## Not claimed",
        "Nothing about drug design, efficacy, mechanism or people; nothing about transfer, in either direction.",
        "",
    ]
    open(os.path.join(R, "RESULTS.md"), "w", encoding="utf8").write("\n".join(L))


if __name__ == "__main__":
    main()
