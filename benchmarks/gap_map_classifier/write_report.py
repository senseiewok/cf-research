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


def main():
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
        "- Controls, a planted defect that must fail, a synthetic table, inclusion-mode tests and transcript parity passed "
        "before counts were printed (the run refuses otherwise).",
        "- Transcript-coordinate check on canonical splice changes, by transcript version in the ClinVar title: %s. "
        "Records titled under NM_000492.3 (%d included) had no canonical splice SNVs to test, so equivalence of the two "
        "versions' numbering is **not verified**." % (
            "; ".join("%s tested %d, mismatches %d" % (k, v["tested"], v["mismatches"]) for k, v in bc.items()),
            r3["transcript_versions_in_titles"].get("NM_000492.3", 0)),
        "- Named alleles: " + "; ".join(named(k) for k in ("W1282X", "G542X", "R553X", "G551D", "F508del", "I507del")) + ".",
        "",
        "## Not done / not claimed",
        "- Mass comparison: **could_not_test** (no gnomAD extract; `gnomad` is manual access).",
        "- No prediction row. Nothing about people, eligibility, treatment, or what a band means for response.",
        "- Not yet: a person's read; a second-round review of the Addendum 2 code by a different model family; a hand check "
        "of the window positions and of the remaining unparsable notations; a check of NM_000492.3 numbering on records that "
        "can test it.",
        "",
    ]
    open(os.path.join(R, "RESULTS.md"), "w", encoding="utf8").write("\n".join(lines))


if __name__ == "__main__":
    main()
