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
    for b, lab in (("A", "A, predicted no protein"), ("B", "B, overlap"), ("C", "C, makes protein"), ("unclassified", "Unclassified")):
        out.append("| %s | %s | %s | %s | %s |" % (lab, f(cp[b]), f(mp[b]), f(ci[b]), f(mi[b])))
    top = "; ".join("%s %s AF %.5f" % (t["band"], t["title"].split(":", 1)[-1][:40], t["AF"]) for t in m["top10"][:4])
    out += ["",
            "**The unclassified-mass cap is %s** (unclassified mass share %.1f%%, cap 15%%). %s" % (
                "EXCEEDED" if m["unclassified_cap_exceeded"] else "not exceeded", m["unclassified_mass_share_primary"],
                "By the pre-registered rule the shares are reported and **not interpreted**; the reading rule's output below is "
                "shown only as computed." if m["unclassified_cap_exceeded"] else ""),
            "Largest mass contributors (F508del removed): %s." % top,
            "D (count share minus mass share, Band A, F508del removed) = %.1f points; leave-one-out for the top 5: %s; with the top k removed (k=1,3,5): %s. "
            "Carried by named alleles (a single record moves D across 15 points): %s." % (
                m["D_primary"], {k: round(v, 1) for k, v in m["D_leave_one_out_top5"].items()},
                {k: round(v, 1) for k, v in m["D_top_k_removed"].items()}, m["carried_by_named_alleles"]),
            "Reading rule as computed (top 5 plus F508del removed from both sides, n=%d): Band A count share %.1f%%, mass share %.1f%%, "
            "gap %.1f points; verdict string: %s. Not interpreted because the cap was exceeded on the primary set." % (
                m["reading_rule"]["n"], m["reading_rule"]["A_count_share"], m["reading_rule"]["A_mass_share"],
                m["reading_rule"]["abs_gap_points"], m["reading_rule"]["verdict"]),
            "Poisson resample of gnomAD allele counts (count share fixed; gnomAD counting error only, not a confidence interval): "
            "D %.1f to %.1f." % (m["D_primary_poisson_interval_gnomad_count_error_only"]["low"],
                                 m["D_primary_poisson_interval_gnomad_count_error_only"]["high"]),
            "Join: %d of %d gnomAD rows tagged P/LP by gnomAD matched an included record (%.1f%%); %d of %d included records have a gnomAD row. "
            "Records without a gnomAD row: %s. gnomAD's ClinVar tags are a snapshot from an earlier ClinVar release than the 2026-11-29 fetch." % (
                m["gnomad_plp_tagged_matched_to_included"], m["gnomad_plp_tagged_rows"], 100 * m["match_rate"],
                m["records_with_gnomad_row"], m["records"], m["zero_mass_groups"]),
            "Per-ancestry shares (F508del removed; groups with fewer than 20 included alleles are suppressed) are in the JSON.",
            ""]
    return ["- Mass comparison: ran once as look 4; see the section below."], out


def main():
    global MASS_LINE
    _ml, MASS_LINES = mass_section()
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
        "sorted into predicted protein-outcome bands by a fixed rule (`../done.md` and its two addenda). They are counts of "
        "**records (variants)**: not people, not cases, not allele frequency, not how common any variant is. ClinVar reflects "
        "what laboratories submitted and how it was classified, so the split is not a measure of disease burden. Evidence "
        "tier T0 until a person outside the lab reads it. These tables are not a result.",
        "",
        "## Three looks, all kept",
        "- **Run 1** (frozen inclusion rule): %d records. Defective inclusion (dropped records titled under NM_000492.3, "
        "including F508del, and records with an empty `cdna_change`). Not a usable table." % r1["all_plp"]["total"],
        "- **Run 2** (inclusion corrected, Addendum 1): %d records. Superseded: it still had the defects listed in "
        "Addendum 2 (a substring-matched review column, `delins` read as `del`, uncertain-endpoint deletions unparsed, a "
        "whole-exon rule order that differed from `done.md`)." % r2["all_plp"]["total"],
        "- **Run 3** (look 3, Addendum 2, written before the run): the table below.",
        "",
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
        "Unclassified, all P/LP: %s (%.1f%% of included records)." % (un, 100.0 * a["unclassified"] / a["total"]),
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
