"""Write READER_PACKET.md from the committed results JSON and the local ClinVar fetch (standard library only).

A short, plain-language packet for a person outside the lab who has agreed to check the tables.
Numbers and records come from the JSON files and from out/ (the local ClinVar fetch, not committed;
run fetch_clinvar.py first); the questions are fixed text. The edge-case sample is seeded.
"""
import json
import os
import random

import band_classifier as bc

HERE = os.path.dirname(os.path.abspath(__file__))
R = os.path.join(HERE, "results")
OUT = os.path.join(HERE, "out")
SEED = 20261129
WORDS = {"A": "predicted to make no protein", "B": "overlap (uncertain)", "C": "makes protein by consequence",
         "unclassified": "could not be classed by the rules"}
SHORT = {"A": "A, predicted no protein", "B": "B, overlap (uncertain)", "C": "C, makes protein by consequence",
         "unclassified": "Unclassified"}


def esc(t):
    return (t or "").replace("[", "\\[").replace("]", "\\]")


def link(uid, title):
    return "[%s](https://www.ncbi.nlm.nih.gov/clinvar/variation/%s/)" % (esc(title.split(":", 1)[-1][:64]), uid)


def edge_cases():
    tr = bc.Transcript(*bc.parse_genbank_exons(open(os.path.join(OUT, "NM_000492.4.gb"), encoding="utf8").read()))
    rec = json.load(open(os.path.join(OUT, "clinvar_cftr_plp.json"), encoding="utf8"))
    rows = []
    for uid, r in sorted(rec.items(), key=lambda kv: int(kv[0])):
        cd, reason = bc.include(r, "v2")
        if reason:
            continue
        b, w = bc.classify(tr, cd, r.get("molecular_consequence_list") or [], r.get("obj_type", ""))
        rows.append({"uid": uid, "title": r["title"], "cdna": cd, "band": b, "why": w})
    rng = random.Random(SEED)
    pools = [
        ("in the last-exon window (the 50-base rule)", [x for x in rows if bc.in_window(tr, x["cdna"])], 3),
        ("whole-exon deletion rule", [x for x in rows if "whole-exon" in x["why"]], 2),
        ("notation the rules could not parse", [x for x in rows if x["why"] == "unparsable c. change"], 2),
        ("titled under the older transcript NM_000492.3", [x for x in rows if "NM_000492.3" in x["title"]], 1),
        ("drawn at random from Group A", [x for x in rows if x["band"] == "A"], 2),
        ("drawn at random from Group C", [x for x in rows if x["band"] == "C"], 2),
    ]
    out = []
    for label, pool, k in pools:
        for x in rng.sample(pool, min(k, len(pool))):
            out.append((label, x))
    return out


def main():
    r3 = json.load(open(os.path.join(R, "results_run3_v2_inclusion.json"), encoding="utf8"))
    m = json.load(open(os.path.join(R, "mass_comparison_run4.json"), encoding="utf8"))
    a = r3["all_plp"]
    ex = r3["excluded"]
    micro = ex.get("object type: Microsatellite", 0)
    hap = ex.get("object type: Haplotype", 0)
    noc = ex.get("no c. change on an NM_000492 transcript", 0)
    lines = [
        "# Reader packet: please check twenty-one records (about 30 minutes)",
        "",
        "**Draft for the maintainer to approve or change before it is sent.** For one person outside the lab, such as a geneticist, a genetic counselor "
        "or someone who works with variant data. We are not asking you to endorse anything. We are asking you to look for what we got wrong. "
        "Everything here is a draft (evidence tier T0) and **nothing is a result until you or someone like you has read it**.",
        "",
        "## What we did, in a few sentences",
        "ClinVar returned %d CFTR records that at least one submitter classed as pathogenic or likely pathogenic. After a fixed set of exclusions (below), "
        "%d records could be sorted by a written rule into groups, using only each record's own notation and ClinVar's consequence labels. "
        "This is our third version of that table: the first two had defects that we found and fixed, and the history is kept in the repository. "
        "We then asked how much each group weighs in the gnomAD v4.1.2 population database. One record dominated that weight, so a limit we set in advance "
        "(15%% of the weight in unclassified records) was exceeded, and we did not interpret the weights." % (r3["records_fetched"], a["total"]),
        "",
        "## What is not in the table",
        "The %d records left out are: classifications other than pathogenic or likely pathogenic on the fetched record (conflicting, uncertain, benign, drug response and a few others); "
        "%d records ClinVar types as Microsatellite, which includes the repeat-notation I507del; %d haplotype records; and %d records with no c. change on an NM_000492 transcript. "
        "Groups A and C therefore leave out a known class of pathogenic records written in repeat notation." % (
            r3["excluded_total"], micro, hap, noc),
        "",
        "## What we are not claiming",
        "Nothing about people with cystic fibrosis, how many people carry any group, who can or cannot take a medicine, or what a group means for treatment. "
        "In particular, a percentage of ClinVar records is **not** a percentage of people. ClinVar shows what laboratories submitted. gnomAD is mostly people not selected for CF.",
        "",
        "## The rule in plain words (the full text is `done.md`; 'stop-gaining' means the same as 'nonsense')",
        "- **Group A, predicted to make no protein:** a stop-gaining or frameshift change that is not in the last exon or the last 50 bases before the last exon-exon junction; "
        "a change to the two bases at either end of an intron (these can also cause an in-frame exon skip, which we do not model); "
        "a deletion of whole exons that is not a multiple of three bases.",
        "- **Group B, overlap (uncertain):** a stop-gaining or frameshift change that is in the last exon or the last 50 bases before the junction; "
        "a change 3 to 8 bases inside an intron when ClinVar labels it only 'intron variant' (we read the start of the change only); "
        "start-loss or stop-loss; a whole-exon deletion that is a multiple of three bases.",
        "- **Group C, makes protein by consequence:** missense, synonymous (some of these act through splicing, which we do not model) and small in-frame insertions or deletions. "
        "This includes F508del; 'makes protein' here means a protein is made, not that it works.",
        "- **Unclassified:** anything else, with the reason shown.",
        "- Rule order when more than one applies: Group A first, then B, then C. Records whose consequence labels fall in two different groups are left unclassified.",
        "",
        "## Known gaps in our rule (checking these is welcome)",
        "A whole-exon deletion is recognised only when both ends of the range are written as intron positions; a range that ends in the 5' or 3' untranslated region is not. "
        "The 3 to 8 base intron rule reads only the start of a range. We do not check that an intron offset sits next to an exon boundary. "
        "26 notations could not be parsed at all. For %d records titled under the older transcript NM_000492.3 we have not verified that the numbering matches NM_000492.4." % (
            r3["transcript_versions_in_titles"].get("NM_000492.3", 0)),
        "",
        "## The table you are being asked to check (counts of ClinVar records, not people)",
        "| Group | ClinVar records | Share of the %d |" % a["total"],
        "|-|-|-|",
    ]
    for b in ("A", "B", "C", "unclassified"):
        lines.append("| %s | %d | %.1f%% |" % (SHORT[b], a[b], 100.0 * a[b] / a["total"]))
    lines += [
        "",
        "## Part 1: ten well-known records (not a representative sample)",
        "These are the ten with the most gnomAD weight once F508del (record 7105) is set aside, so most are well-known alleles whose group a geneticist can confirm in seconds. "
        "Agreement on these says little about the harder parts of the rule; Part 2 is for those. Please open each ClinVar page and tell us whether our group fits the rule above.",
        "",
        "| # | ClinVar record | Our group | gnomAD allele frequency (count of alleles) |",
        "|-|-|-|-|",
    ]
    for i, t in enumerate(m["top10"], 1):
        lines.append("| %d | %s | %s (%s) | %.5f (%d of %d) |" % (
            i, link(t["uid"], t["title"] or ""), t["band"], WORDS.get(t["band"], ""), t["AF"], t["AC"], t["AN"]))
    lines += [
        "",
        "The first record carries %.0f%% of the weight in the table with F508del removed. It is in our table as an ordinary pathogenic or likely pathogenic record "
        "(ClinVar classification on the fetched record: Pathogenic/Likely pathogenic, multiple submitters, no conflicts; ClinVar consequence 'intron variant'; the rules could not classify it). "
        "A web snippet, which we have **not** checked, says ClinVar also describes it as a pathogenic susceptibility variant with variable penetrance. "
        "The gnomAD export shows an allele frequency of about 0.029; the snippet said about 3.6%% in genomes, and we have not explained the difference." % m["unclassified_mass_share_primary_joint_filter_pass_only"],
        "",
        "## Part 2: edge cases, drawn by a seeded random sample (seed %d) from each part of the rule" % SEED,
        "These test the parts of the rule that Part 1 does not. Please tell us whether our group is right and whether the rule text, applied by hand, gives the same answer.",
        "",
        "| # | Why it is here | ClinVar record | Our group, and why |",
        "|-|-|-|-|",
    ]
    for i, (label, x) in enumerate(edge_cases(), 11):
        lines.append("| %d | %s | %s | %s (%s); %s |" % (i, label, link(x["uid"], x["title"]), x["band"], WORDS.get(x["band"], ""), x["why"][:80]))
    lines += [
        "",
        "## Questions",
        "1. Is a susceptibility allele such as the poly-T tract variant meaningful in a table that asks about 'makes no protein' versus 'makes protein'?",
        "2. Is our rule for where a stop-gaining or frameshift change escapes decay (last exon, or within 50 bases of the last junction) a fair rule for CFTR?",
        "3. Do any of the twenty-one records belong in a different group, and why?",
        "4. Is there a standard field or tool we should have used instead of writing this rule?",
        "5. Is anything in this packet misleading, over-claimed, or likely to be misread?",
        "",
        "## How to reply",
        "This section is filled in by the lab's maintainer, who chooses and contacts the reader and records where your reply lives. "
        "The lab's agents do not contact anyone.",
        "",
        "## Where this came from",
        "ClinVar records fetched on %s (%d records); gnomAD v4.1.2 export, file SHA-256 %s...; scripts and the full history, including two earlier tables that had "
        "defects, are in `benchmarks/gap_map_classifier/` (`results/RESULTS.md`, `done.md`, `failures.jsonl`)." % (
            r3["manifest"]["fetched_on_local"], r3["records_fetched"], m["gnomad_file_sha256"][:16]),
        "",
    ]
    with open(os.path.join(HERE, "READER_PACKET.md"), "w", encoding="utf8") as f:
        f.write("\n".join(lines))


if __name__ == "__main__":
    main()
