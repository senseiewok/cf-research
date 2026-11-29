"""Write READER_PACKET.md from the committed results JSON (standard library only).

A short, plain-language packet for a person outside the lab who has agreed to check the
tables. Every number and record comes from the JSON files; the questions are fixed text.
"""
import json
import os

HERE = os.path.dirname(os.path.abspath(__file__))
R = os.path.join(HERE, "results")

BAND_WORDS = {"A": "predicted to make no protein", "B": "overlap (uncertain)", "C": "makes protein by consequence",
              "unclassified": "could not be classed by the rules"}


def main():
    r3 = json.load(open(os.path.join(R, "results_run3_v2_inclusion.json"), encoding="utf8"))
    m = json.load(open(os.path.join(R, "mass_comparison_run4.json"), encoding="utf8"))
    a = r3["all_plp"]
    p = m["F508del_removed_primary"]
    lines = [
        "# Reader packet: please check ten records (about 20 minutes)",
        "",
        "For one person outside the lab, such as a geneticist, a genetic counselor or someone who works with variant data. "
        "We are not asking you to endorse anything. We are asking you to look for what we got wrong. "
        "Everything here is a draft (evidence tier T0) and **nothing is a result until you or someone like you has read it**.",
        "",
        "## What we did, in three sentences",
        "We took %d ClinVar records for CFTR that ClinVar classes as pathogenic or likely pathogenic, and sorted each into one of three groups by a written rule "
        "(below), using only the record's own notation and ClinVar's consequence labels. We then looked at how much each group weighs in the gnomAD v4.1.2 "
        "population database. One record dominated that weight, so a limit we set in advance (15%% of the weight in unclassified records) was exceeded, and we "
        "did not interpret the weights." % a["total"],
        "",
        "## What we are not claiming",
        "Nothing about people with cystic fibrosis, how many people carry any group, who can or cannot take a medicine, or what a group means for treatment. "
        "ClinVar counts show what laboratories submitted. gnomAD is mostly people not selected for CF.",
        "",
        "## The rule in plain words (the full text is `done.md`)",
        "- **Group A, predicted to make no protein:** a stop-gaining or frameshift change that is not in the last exon or the last 50 bases before the last exon junction; "
        "a change to the two bases at either end of an intron; a deletion of whole exons that is not a multiple of three bases.",
        "- **Group B, overlap:** the same kinds of change when they are in the last exon or the last 50 bases before it; changes just inside an intron (3 to 8 bases); "
        "start-loss or stop-loss; in-frame whole-exon deletions.",
        "- **Group C, makes protein by consequence:** missense, synonymous and in-frame small insertions or deletions (this includes F508del).",
        "- **Unclassified:** anything else, shown with the reason.",
        "",
        "## The table you are being asked to check",
        "| Group | ClinVar records (all P/LP) | Share |",
        "|-|-|-|",
    ]
    for b, lab in (("A", "A, no protein"), ("B", "B, overlap"), ("C", "C, makes protein"), ("unclassified", "Unclassified")):
        lines.append("| %s | %d | %.1f%% |" % (lab, a[b], 100.0 * a[b] / a["total"]))
    lines += [
        "",
        "## Ten records to check",
        "These are the ten that carry the most gnomAD weight once F508del is set aside (F508del is record 7105). "
        "Please open each ClinVar page and tell us whether our group fits the rule above.",
        "",
        "| # | ClinVar record | Our group | gnomAD allele frequency (count of alleles) |",
        "|-|-|-|-|",
    ]
    for i, t in enumerate(m["top10"], 1):
        lines.append("| %d | [%s](https://www.ncbi.nlm.nih.gov/clinvar/variation/%s/) | %s (%s) | %.5f (%d of %d) |" % (
            i, (t["title"] or "").split(":", 1)[-1][:60].replace("[", "\\[").replace("]", "\\]"), t["uid"], t["band"], BAND_WORDS.get(t["band"], ""), t["AF"], t["AC"], t["AN"]))
    lines += [
        "",
        "The first record carries %.0f%% of the weight in the table with F508del removed. We have a web snippet, which we have not checked, that says ClinVar lists it "
        "as a pathogenic susceptibility variant with variable penetrance." % m["unclassified_mass_share_primary_joint_filter_pass_only"],
        "",
        "## Questions",
        "1. Is a susceptibility allele such as the poly-T tract variant meaningful in a table that asks about 'makes no protein' versus 'makes protein'?",
        "2. Is our rule for where a stop-gaining or frameshift change escapes decay (last exon, or within 50 bases of the last junction) a fair rule for CFTR?",
        "3. Do any of the ten records belong in a different group, and why?",
        "4. Is there a standard field or tool we should have used instead of writing this rule?",
        "5. Is anything in this packet misleading, over-claimed, or likely to be misread?",
        "",
        "## How to reply",
        "This section is filled in by the lab's maintainer, who chooses and contacts the reader and records where your reply lives. "
        "The lab's agents do not contact anyone.",
        "",
        "## Where this came from",
        "ClinVar records fetched on %s (%d records); gnomAD v4.1.2 export, file SHA-256 %s...; scripts and the full history, including three earlier runs that had "
        "defects, are in `benchmarks/gap_map_classifier/` (`RESULTS.md`, `done.md`, `failures.jsonl`)." % (
            r3["manifest"]["fetched_on_local"], r3["records_fetched"], m["gnomad_file_sha256"][:16]),
        "",
    ]
    open(os.path.join(HERE, "READER_PACKET.md"), "w", encoding="utf8").write("\n".join(lines))


if __name__ == "__main__":
    main()
