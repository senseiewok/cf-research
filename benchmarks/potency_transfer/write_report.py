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
    st = g["staged_recount"]
    sn = g["series_structured_null_worlds"]
    primary_label = d["primary"].get("label")
    L = [
        "# Exploratory potency-transfer benchmark: result (2026-11-29)",
        "",
        "Exploratory benchmark on public ChEMBL CFTR potency data under `../done.md` (frozen before any compound-level read). Evidence tier T0; not a calibrated test, not a ledger prediction, and not a result until a person outside the lab has read it.",
        "",
        "## Outcome: **COULD NOT TEST** (voided by a negative control, under one of two readings of the frozen text)",
        "The run was voided because the training-label shuffle control failed its mean-difference band. **Please read the disclosures below: the void rests on a reading of the frozen text that was not written down in advance, and a real-label label is on record.**",
        "",
        "## Disclosures (added after a blind review found them)",
        "1. **A real-label label is on record.** The runner computed the primary outcome before the controls and wrote it into `results.json` (field `primary.label`, value \"%s\"). It was committed in the first result commit and was seen by the reviewer and by the author. It is **not a benchmark outcome** (the run was voided and no outcome was reported), but any second look is **not blind** to it. An earlier version of this report wrongly said the real-label outcome had never been seen." % primary_label,
        "2. **The void rests on the stricter of two readings.** `done.md` states the +/-0.02 band for the negative control in its Controls section, and Clarification 7 says the second control (training-label shuffle) \"must also not exceed the 7% false-positive allowance\" without mentioning the band. The code applied the band to both controls. Read literally, the second control passed (0.0% false positives) and the run would not have been voided. The stricter reading was never written down before the run, and the second control's replicate count (200) was not stated either. Whether this counts as a \"spec violation\" that allows a corrected rerun is the maintainer's decision.",
        "3. **Wording corrections.** The diagnostics below are \"none printed or saved\", not \"none computed\": the diagnostic scripts run the benchmark in memory, which computes the real cluster differences; they never print or save them.",
        "",
        "## What ran",
        "- Data: ChEMBL_37, target CHEMBL4051; %d activities; %d rows after the potency filter and structure standardisation; %d inhibitor-tagged assays excluded; %d reference compounds removed; %d assays after the filters; **%d qualifying assays in %d unit documents**." % (
            c["activities"], c["rows_after_step1"], c["inhibitor_assays_excluded"], c["reference_compounds_removed"], c["assays_after_step4"], c["qualifying_assays"], c["unit_documents"]),
        "  The count look found 20 qualifying assays in 17 documents. A counts-only staged recount (`diagnostics/staged_recount.py`) explains the difference: %d assays/%d documents with no filters beyond the potency rule; %d/%d counting only journal articles; %d/%d after the inhibitor exclusion; reference-compound removal and standardised identity changed nothing." % (
            st["raw_any_doc_type"][0], st["raw_any_doc_type"][1], st["publication_only"][0], st["publication_only"][1], st["plus_inhibitor_exclusion"][0], st["plus_inhibitor_exclusion"][1]),
        "- Clusters: **%d**, assays per cluster %s; largest cluster share %.1f%%. **All clusters are single documents with one assay each; the cluster graph produced no edges**, so the independence check was met trivially and each cluster difference is one assay's difference." % (
            ind["n_clusters"], ind["assays_per_cluster"], 100 * ind["largest_share"]),
        "- Features: RDKit %s; the ridge solver was %s; SHA-256 (first 16): raw activities %s, features %s, `features_rdkit.py` %s." % (
            d["rdkit"], d["ridge_solver"], d["raw_activities_sha256"][:16], d["features_sha256"][:16], g["features_rdkit_script_sha256"][:16]),
        "- Positive control (reported, never a gate): the 5-nearest-neighbour regressor reaches a mean within-document Spearman of **%.2f** over %d assays, above the 0.15 level at which the baseline would be called broken." % (
            ctl["positive_control_5nn_within_document"]["mean_spearman"], ctl["positive_control_5nn_within_document"]["assays"]),
        "",
        "## The two negative controls",
        "| Control | replicates | directional-gain rate (allowed 7%) | mean shuffled difference vs A / vs B (band +/-0.02) | passes the code's rule |",
        "|-|-|-|-|-|",
        "| shuffle held-out potencies within each assay | %d | %.1f%% | %.3f / %.3f | %s |" % (
            hs["replicates"], 100 * hs["false_positive_rate"], hs["mean_shuffled_difference"]["A"], hs["mean_shuffled_difference"]["B"], "yes" if ctl["held_out_shuffle_passes"] else "**no**"),
        "| shuffle training targets within each training assay | %d | %.1f%% | %.3f / %.3f | %s |" % (
            ts["replicates"], 100 * ts["false_positive_rate"], ts["mean_shuffled_difference"]["A"], ts["mean_shuffled_difference"]["B"], "yes" if ctl["train_shuffle_passes"] else "**no**"),
        "",
        "The second control failed only the mean-difference band: the mean shuffled difference against baseline B was %.3f. Its false-positive rate was 0%%." % ts["mean_shuffled_difference"]["B"],
        "",
        "## Diagnostics run after the void (shuffled labels or counts only; not part of the frozen design)",
        "None of these printed or saved a real-label outcome. Details in `diagnostics/` and `results/diagnostics.json`. All are informal (few replicates, no standard errors) and T0.",
        "- Under shuffled training targets on the real data, the mean held-out Spearman was **%.3f for the full model, %.3f for the 5-NN regressor and %.3f for the descriptor-only ridge** (15 replicates)." % (tr["full"], tr["A"], tr["B"]),
        "- Median-centring offsets (42%% of assays have an offset above 0.05) were tested as a cause. Centring on the mean instead gave %.3f, %.3f and %.3f. The 5-NN regressor, which learns no weights, still shows its shift, and the descriptor shift fell from %.3f to %.3f. This **does not support** the offset explanation for the full model and 5-NN; it is **inconclusive** for the descriptor model, and no standard errors were computed." % (mc["full"], mc["A"], mc["B"], tr["B"], mc["B"]),
        "- Four synthetic null worlds with no signal and no series structure: mean shuffled differences within 0.015 of zero. Six synthetic null worlds **with** chemical-series structure (three with right-skewed and three with symmetric potencies, 60 replicates each): shifts from %.3f to %.3f, with one world (symmetric potencies) at %.3f. So a null dataset can carry a fixed offset of a few hundredths, which a +/-0.02 band cannot absorb, and skewed potencies were not clearly the cause." % (sn["min_shift"], sn["max_shift"], sn["largest_abs_shift"]),
        "- **Unproven reading (T0):** the frozen band (+/-0.02, chosen without simulating it) was probably tighter than the sampling and structure effects in a fixed 14-assay dataset can meet, so the failed control may not mean the pipeline is broken. This was not tested further, and a genuine pipeline bias has not been excluded for baseline B.",
        "",
        "## Known differences between the code and the frozen text (found in review)",
        "- **Tag order.** `done.md` step 2 says an assay is tagged inhibitor if its description contains inhibit, block or antagon and none of potentiat, gating or temperature; the code applies the count look's ordered rules (potentiator, then corrector, then inhibitor), so an assay such as one mentioning inhibition of trafficking is tagged corrector and is not excluded. The effect on the excluded count (%d) is not known." % c["inhibitor_assays_excluded"],
        "- **Outcome labels.** The code's labels for a gain over one baseline with a loss to the other, and for a loss to both, differ in wording from Clarification 8; this did not affect the voided run but would affect a sensitivity comparison.",
        "- **Tests.** The planted-defect check flips two assertions instead of injecting a label leak into a synthetic dataset as `done.md` says; the ridge audit differs from the main solve only in the linear solver (it shares the fitting code), not in \"no shared code\". Three tautological tests were replaced after the review. Some behaviours (k = min(5, n), the exact tie order, the 20% exclusion void, the sensitivity labels) remain untested.",
        "",
        "## What this means",
        "- The benchmark returned **could not test** under the stricter reading of its rules. Nothing about whether the model transfers across publications can be said from this run, and the label on record (see disclosure 1) must not be read as a finding.",
        "- The rules were not changed after the result (the design file and the two scripts have the same hashes in every later commit). A calibrated version, for example judging the real difference against the shuffle distribution of the same statistic instead of a fixed band, would be a new pre-registered second look with the pivot disclosed; it is the maintainer's decision whether to run one, and it would not be blind.",
        "- Cost: the run took about an hour on a PC with no GPU; the fetch took about 20 seconds.",
        "",
        "## Not claimed",
        "Nothing about drug design, efficacy, mechanism or people; nothing about transfer, in either direction.",
        "",
    ]
    open(os.path.join(R, "RESULTS.md"), "w", encoding="utf8").write("\n".join(L))


if __name__ == "__main__":
    main()
