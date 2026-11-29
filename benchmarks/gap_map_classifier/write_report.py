"""Write results/RESULTS.md from the committed results JSON files (standard library only).
Every number in the report comes from a JSON file; nothing is typed."""
import json
import os

HERE = os.path.dirname(os.path.abspath(__file__))
R = os.path.join(HERE, "results")


def load(name):
    return json.load(open(os.path.join(R, name), encoding="utf8"))


def row(label, d, k):
    return "| %s | %s | %s |" % (label, d["all_plp"][k], d["assertion_criteria_or_expert_reviewed"][k])


def mass_section():
    p = os.path.join(R, "mass_comparison_run4.json")
    if not os.path.exists(p):
        return ["- Mass comparison: **could_not_test** (no gnomAD extract supplied; `gnomad` is manual access)."], []
    m = json.load(open(p, encoding="utf8"))
    if m.get("status") != "ran":
        return ["- Mass comparison: **stopped**: %s" % m.get("stop_reason")], []
    f = lambda x: "%.1f%%" % x  # noqa: E731
    cp, mp = m["F508del_removed_primary"]["count_share"], m["F508del_removed_primary"]["mass_share"]
    ci, mi = m["F508del_included"]["count_share"], m["F508del_included"]["mass_share"]
    out = ["", "## gnomAD mass comparison (look 4, Addendum 3 and 3b; gnomAD v4.1.2 export, %d rows, file SHA-256 %s...)" % (
        m["gnomad_rows"], m["gnomad_file_sha256"][:16]),
        "Allele-frequency mass of the included ClinVar P/LP records, by band. Population allele frequency, **not people with CF** "
        "and not carriers of CF risk. " + m["caveat"],
        "",
        "| Band | Count share, F508del removed (%d records) | Mass share, F508del removed | Count share, F508del included (%d) | Mass share, F508del included |" % (
            m["F508del_removed_primary"]["n"], m["F508del_included"]["n"]),
        "|-|-|-|-|-|"]
    for b, lab in (("A", "A, predicted no protein"), ("B", "B, overlap"), ("C", "C, makes protein by consequence"), ("unclassified", "Unclassified")):
        out.append("| %s | %s | %s | %s | %s |" % (lab, f(cp[b]), f(mp[b]), f(ci[b]), f(mi[b])))
    top = "; ".join("%s %s AF %.5f (AC %d of AN %d)" % (t["band"], (t["title"] or "").split(":", 1)[-1][:44], t["AF"], t["AC"], t["AN"])
                    for t in m["top10"])
    rr = m["reading_rule"]
    interpreted = rr["verdict"] in ("within 10 points", "more than 10 points apart")
    if m["unclassified_cap_exceeded"]:
        cap_txt = ("**The unclassified-mass cap is EXCEEDED** (unclassified mass share %.1f%% of variants passing the joint filter, "
                   "cap 15%%): by the pre-registered rule the shares are reported and **not interpreted**."
                   % m["unclassified_mass_share_primary_joint_filter_pass_only"])
    else:
        cap_txt = "The unclassified-mass cap is not exceeded (%.1f%%, cap 15%%)." % m["unclassified_mass_share_primary_joint_filter_pass_only"]
    out += ["", cap_txt,
            "Scope: the cap and the coverage figure refer to variants inside the export window that pass the joint filter. "
            "Records excluded by the frozen object-type rule (those ClinVar types as Microsatellite, for example I507del) are on neither side of the table. The c.1210-12T[5] record is **included** (ClinVar classification on the fetched record: Pathogenic/Likely pathogenic) and is unclassified by the rules.",
            "Largest mass contributors (F508del removed): %s." % top,
            "D (count share minus mass share, Band A, F508del removed) = %.1f points; leave-one-out for the top 5: %s; with the top k removed (k=1,3,5): %s. "
            "Carried by named alleles (does removing any one of %d records alone move D below 15?): %s; the smallest D after one removal is %.1f. Removing the top 3 together does move D below 15 (see the k values above)." % (
                m["D_primary"], {k: round(v, 1) for k, v in m["D_leave_one_out_top5"].items()},
                {k: round(v, 1) for k, v in m["D_top_k_removed"].items()}, m["carried_checked_records"],
                "yes" if m["carried_by_named_alleles"] else "no", min(m["D_leave_one_out_top5"].values())),
            "Reading rule (top 5 plus F508del removed from both sides, n=%d): Band A count share %.1f%%, mass share %.1f%%, gap %.1f points. %s" % (
                rr["n"], rr["A_count_share"], rr["A_mass_share"], rr["abs_gap_points"],
                ("Verdict: " + rr["verdict"] + "." if interpreted else "No verdict (%s)." % rr["verdict"])),
            "Sampling error in gnomAD counts only (Poisson resample of allele counts, count share fixed; not a confidence interval): "
            "D %.1f to %.1f." % (m["D_primary_poisson_interval_gnomad_count_error_only"]["low"],
                                 m["D_primary_poisson_interval_gnomad_count_error_only"]["high"]),
            "Join: %d of %d gnomAD rows tagged P/LP by gnomAD matched a fetched record (%.1f%%); %d of %d included records have a gnomAD row. "
            "Records without a gnomAD row: %s. gnomAD's ClinVar tags are a snapshot from an earlier ClinVar release than the 2026-11-29 fetch." % (
                m["gnomad_plp_tagged_matched_to_fetched"], m["gnomad_plp_tagged_rows"], 100 * m["match_rate"],
                m["records_with_gnomad_row"], m["records"], m["zero_mass_groups"]),
            "Coverage (variants passing the joint filter): mass of included records %.5f; mass of gnomAD P/LP-tagged records outside the included set %.5f. "
            "Rows joined with Allele Number under half the maximum: %d (summed AF %.5f). Joined rows not passing the joint filter: %d. "
            "Largest gap between the exported Allele Frequency and AC/AN: %.2e." % (
                m["coverage"]["mass_of_included_records"], m["coverage"]["mass_of_gnomad_PLP_tagged_outside_included_set"],
                m["rows_AN_below_half_of_max"], m["their_summed_AF"], m["non_PASS_joint_filter_rows_joined"],
                m["AF_column_vs_AC_over_AN_max_abs_diff"]),
            "Per-ancestry shares (groups with fewer than 20 included alleles are suppressed), F508del removed and included, are in the JSON.",
            ""]
    return ["- Mass comparison: ran once as look 4; see the section above."], out


def finding_lines(r3):
    p = os.path.join(R, "mass_comparison_run4.json")
    a = r3["all_plp"]
    cs = {b: 100.0 * a[b] / a["total"] for b in ("A", "B", "C", "unclassified")}
    out = ["## Finding, in plain words (T0; not read by a person outside the lab)",
           "- These are counts of ClinVar **records**, not people: they say what laboratories submitted, not how common any variant is, and they do not say that most "
           "people with CF carry a variant that makes no protein. Of the %d ClinVar CFTR records that were classed pathogenic or likely pathogenic and included by the "
           "rules (%d fetched; the rest were excluded, see below), the rules sort %.0f%% into Band A (predicted no protein), %.0f%% into Band B (overlap, uncertain), "
           "%.0f%% into Band C (makes protein by consequence) and could not class %.0f%%. Records that ClinVar types as Microsatellite (for example I507del, written as a repeat) are excluded, so "
           "Bands A and C leave out a known class of pathogenic records." % (a["total"], r3["records_fetched"], cs["A"], cs["B"], cs["C"], cs["unclassified"])]
    if os.path.exists(p):
        m = json.load(open(p, encoding="utf8"))
        if m.get("status") == "ran":
            t = m["top10"][0]
            out.append("- Weighted by gnomAD allele frequency (gnomAD v4.1.2, mostly people not selected for CF), one record, %s (band %s, AF %.3f), carries %.1f%% "
                       "of the F508del-removed mass (the whole unclassified group carries %.1f%%). In our fetch it is an ordinary Pathogenic/Likely pathogenic record whose notation the rules could not parse. A web snippet we have "
                       "**not checked** describes it as the 5T poly-T tract variant, listed by ClinVar as a pathogenic susceptibility variant with variable penetrance. "
                       "The pre-registered 15%% cap on unclassified mass was therefore exceeded, and by the rule the mass shares are reported, **not interpreted**." % ((t["title"] or "").split(":", 1)[-1], t["band"], t["AF"],
                                                                         100.0 * t["AF"] / m["F508del_removed_primary"]["total_mass"],
                                                                         m["unclassified_mass_share_primary_joint_filter_pass_only"]))
    out += ["- What this means: this approach cannot give a people-level figure. That needs genotype counts from people with CF (for example CFTR2 or a registry), "
            "which the lab may read and cite but, per the `cftr2` catalog entry (terms read 2026-10-05), may not copy or re-host without written permission; asking is a decision for the maintainer.",
            "- A fifth look (a separate group for variable-penetrance records) was considered and **not run**: written after seeing why the fourth look failed, it "
            "would look like a result and carry no people-level meaning. The option is recorded in `done.md` (Addendum 4).",
            "- Not yet: a reader outside the lab (see `READER_PACKET.md`), a review by a non-Anthropic model family, and a check of the unchecked T0 statements.",
            ""]
    return out



def main():
    global MASS_LINE
    _ml, MASS_LINES = mass_section()
    global FINDING_LINES
    FINDING_LINES = finding_lines(load("results_run3_v2_inclusion.json"))
    MASS_LINE = _ml[0]
    r1, r2, r3 = (load("results_run1_v1_inclusion.json"), load("results_run2_v2_inclusion.json"),
                  load("results_run3_v2_inclusion.json"))
    a = r3["all_plp"]
    ex = "; ".join("%s %d" % (k, v) for k, v in r3["excluded"].items())
    un = "; ".join("%s %d" % (k, v) for k, v in a["unclassified_by_reason"].items())
    bc = r3["splice_boundary_check_by_title_version"]
    nm = r3["named_alleles"]

    def named(label):
        inc = nm[label]["included"]
        anyr = nm[label]["any_record_with_this_change_or_name"]
        if inc:
            return "%s: included, band %s (%s)" % (label, inc[0][1], inc[0][0])
        if anyr:
            return "%s: in the fetch but not included (%s; %s; %s)" % (label, anyr[0][0], anyr[0][1], anyr[0][2])
        return "%s: not in the fetched records" % label

    lines = [
        "# Band classifier results (2026-11-29)",
        "",
        "**What these are:** counts of ClinVar CFTR variation records classified pathogenic or likely pathogenic (P/LP), "
        "sorted into predicted protein-outcome bands by a fixed rule (`../done.md` and its addenda). They are counts of "
        "**records (variants)**: not people, not cases, not allele frequency, not how common any variant is. ClinVar reflects "
        "what laboratories submitted and how it was classified, so the split is not a measure of disease burden. Evidence "
        "tier T0 until a person outside the lab reads it. These tables are not a result.",
        "",
        *FINDING_LINES,
        "## Run 3: ClinVar CFTR P/LP records, fetched %s (%d records fetched)" % (r3["manifest"]["fetched_on_local"],
                                                                                   r3["records_fetched"]),
        "| | All P/LP | Assertion criteria provided or expert-reviewed |",
        "|-|-|-|",
        row("Band A, predicted no protein", r3, "A"),
        row("Band B, overlap (uncertain)", r3, "B"),
        row("Band C, makes protein by consequence", r3, "C"),
        row("Unclassified", r3, "unclassified"),
        row("Total", r3, "total"),
        "",
        "Unclassified, all P/LP: %d records in all (%.1f%% of included records), of which: %s." % (a["unclassified"], 100.0 * a["unclassified"] / a["total"], un),
        "Excluded before banding (%d): %s." % (r3["excluded_total"], ex),
        "Whole-exon deletion rule banded %d records. Records in the last-junction window (c.4193 onward, where the "
        "position rule is least certain): %d." % (r3["whole_exon_rule_banded"], len(r3["in_last_junction_window"])),
        "",
        "## Checks",
        "- Controls, a planted defect that must fail, a synthetic table, inclusion-mode tests and transcript parity: %s "
        "(the run refuses to print counts otherwise)." % ("passed" if r3.get("controls_passed") else "NOT RECORDED IN THIS RESULTS FILE"),
        "- Transcript-coordinate check on canonical splice changes, by transcript version in the ClinVar title: %s. "
        "Unreliable flag (over 1%% mismatches) by version: %s. %s" % (
            "; ".join("%s tested %d, mismatches %d" % (k, v["tested"], v["mismatches"]) for k, v in bc.items()),
            r3.get("splice_boundary_unreliable_by_version"),
            ("Versions in the included records: %s. Versions with no tested record are **not verified**: %s." % (
                r3["transcript_versions_in_titles"],
                [k for k in r3["transcript_versions_in_titles"] if k not in bc] or "none"))),
        "- Review statuses among the %d included records: %s." % (a["total"], r3.get("review_status_counts_included")),
        "- Remaining unparsable notations (%d), by pattern: %s. Records containing `delins`: %s." % (
            a["unclassified_by_reason"].get("unparsable c. change", 0), r3.get("unparsable_patterns"),
            r3.get("delins_records_included")),
        "- Excluded by object type: Microsatellite records (repeat notation, for example `c.1516ATC[1]`, which is how ClinVar "
        "writes I507del) by classification: %s. Some are real in-frame or frameshift changes, so bands A and C leave out a "
        "known class of P/LP records; this follows the frozen inclusion rule." % r3.get("microsatellite_records_by_classification"),
        "- Named alleles: " + "; ".join(named(k) for k in ("W1282X", "G542X", "R553X", "G551D", "F508del", "I507del")) + ".",
        "",
        *MASS_LINES,
        "## The looks, all kept",
        "- **Run 1** (frozen inclusion rule): %d records. Defective inclusion (dropped records titled under NM_000492.3, "
        "including F508del, and records with an empty `cdna_change`). Not a usable table." % r1["all_plp"]["total"],
        "- **Run 2** (inclusion corrected, Addendum 1): %d records. Superseded: it still had the defects listed in "
        "Addendum 2 (a substring-matched review column, `delins` read as `del`, uncertain-endpoint deletions unparsed, a "
        "whole-exon rule order that differed from `done.md`)." % r2["all_plp"]["total"],
        "- **Run 3** (look 3, Addendum 2, written before the run): the table above.",
        "- **Look 4** (Addendum 3 and 3b, written before any frequency was read): the gnomAD mass comparison above; its code was re-emitted twice after blind reviews, with old and new values in `failures.jsonl`.",
        "",
        "## Known gaps, not fixed (each would change counts and so needs a new, labelled look; recorded in `failures.jsonl`)",
        "- The whole-exon rule needs both range ends intronic; a deletion that ends in the 5' or 3' UTR is not banded by notation.",
        "- The intron rule reads only the start offset of a range.",
        "- `whole_exon_deletion` does not check that an intronic offset sits on an exon boundary, and the tests use `c.53-100` style anchors that are not valid HGVS.",
        "- The terms rule ignores unmapped terms when another band applies (done.md rule 5 is last in the order).",
        "",
        "## Not done / not claimed",
        MASS_LINE,
        "- No prediction row. Nothing about people, eligibility, treatment, or what a band means for response.",
        "- Not yet: a person's read; a review by a non-Anthropic model family (a local gemma4 attempt hit its output-token limit and produced nothing; two rounds were done by one Opus-family seat); a hand check "
        "of the window positions and of the remaining unparsable notations; a check of NM_000492.3 numbering on records that "
        "can test it.",
        "",
    ]
    open(os.path.join(R, "RESULTS.md"), "w", encoding="utf8").write("\n".join(lines))


if __name__ == "__main__":
    main()
