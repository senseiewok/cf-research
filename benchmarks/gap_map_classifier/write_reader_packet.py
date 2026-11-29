"""Write READER_PACKET.md from the committed results JSON and the local ClinVar fetch (standard library only).

A short, plain-language packet for a person outside the lab who has agreed to check the tables.
Numbers come from the JSON files; the Part 2 records and the 242535 record details come from out/
(the local ClinVar fetch, not committed; run fetch_clinvar.py first); the questions and rule text are
fixed. The edge-case sample is seeded and its size is counted, not typed.
"""
import json
import os
import random
import re

import band_classifier as bc

HERE = os.path.dirname(os.path.abspath(__file__))
R = os.path.join(HERE, "results")
OUT = os.path.join(HERE, "out")
SEED = 20261129
WORDS = {"A": "predicted to make no protein", "B": "overlap (uncertain)", "C": "makes protein by consequence",
         "unclassified": "could not be classed by the rules"}
SHORT = {"A": "A, predicted no protein", "B": "B, overlap (uncertain)", "C": "C, makes protein by consequence",
         "unclassified": "Unclassified"}
NUM = {10: "ten", 20: "twenty", 21: "twenty-one", 22: "twenty-two", 23: "twenty-three", 24: "twenty-four", 25: "twenty-five"}


def esc(t):
    return (t or "").replace("[", "\\[").replace("]", "\\]")


def link(uid, title):
    return "[%s](https://www.ncbi.nlm.nih.gov/clinvar/variation/%s/)" % (esc(title.split(":", 1)[-1][:64]), uid)


def load_rows():
    tr = bc.Transcript(*bc.parse_genbank_exons(open(os.path.join(OUT, "NM_000492.4.gb"), encoding="utf8").read()))
    rec = json.load(open(os.path.join(OUT, "clinvar_cftr_plp.json"), encoding="utf8"))
    rows = []
    for uid, r in sorted(rec.items(), key=lambda kv: int(kv[0])):
        cd, reason = bc.include(r, "v2")
        if reason:
            continue
        b, w = bc.classify(tr, cd, r.get("molecular_consequence_list") or [], r.get("obj_type", ""))
        rows.append({"uid": uid, "title": r["title"], "cdna": cd, "band": b, "why": w,
                     "terms": r.get("molecular_consequence_list") or []})
    return tr, rec, rows


def edge_cases(tr, rows):
    stop_terms = ("nonsense", "frameshift variant")

    def start(x):
        return bc.parse_change(tr, x["cdna"])

    def in_stretch(x):   # stop-gaining or frameshift record whose start is in c.4193..c.4242 (the 50 bases)
        c = start(x)
        return bool(c and c["start_off"] == 0 and not c["start_base"].startswith("*") and 4193 <= c["start_c"] <= 4242
                    and any(t in stop_terms for t in x["terms"]))

    def in_last_exon(x):
        c = start(x)
        return bool(c and c["start_off"] == 0 and (c["start_base"].startswith("*") or c["start_c"] >= 4243)
                    and any(t in stop_terms for t in x["terms"]))

    rng = random.Random(SEED)
    pools = [
        ("stop-gaining or frameshift, within the 50 bases before the last junction (c.4193 to c.4242)", [x for x in rows if in_stretch(x)], 2),
        ("stop-gaining or frameshift, in the last exon (c.4243 onward)", [x for x in rows if in_last_exon(x)], 1),
        ("labelled only 'intron variant', 3 to 8 bases inside an intron (Group B rule)",
         [x for x in rows if x["band"] == "B" and "intron variant" in x["terms"] and x["why"] == "term"], 2),
        ("whole-exon deletion", [x for x in rows if x["why"].startswith("whole-exon")], 1),
        ("whole-exon deletion that also carries a splice label", [x for x in rows if x["why"].startswith("term+whole-exon")], 1),
        ("notation the rules could not parse", [x for x in rows if x["why"] == "unparsable c. change"], 1),
        ("no consequence label we map to a group", [x for x in rows if x["band"] == "unclassified" and x["why"].startswith("no mapped term")], 1),
        ("titled under the older transcript NM_000492.3", [x for x in rows if "NM_000492.3" in x["title"]], 1),
        ("drawn at random from Group A", [x for x in rows if x["band"] == "A"], 1),
        ("drawn at random from Group C", [x for x in rows if x["band"] == "C"], 1),
    ]
    out = []
    for label, pool, k in pools:
        for x in rng.sample(pool, min(k, len(pool))):
            out.append((label, x))
    return out


def reason_text(x):
    why = x["why"]
    terms = ", ".join(x["terms"]) if x["terms"] else "no label"
    return "%s; ClinVar label(s): %s" % (why[:70], terms[:60])


def main():
    r3 = json.load(open(os.path.join(R, "results_run3_v2_inclusion.json"), encoding="utf8"))
    m = json.load(open(os.path.join(R, "mass_comparison_run4.json"), encoding="utf8"))
    tr, rec, rows = load_rows()
    edges = edge_cases(tr, rows)
    total_records = len(m["top10"]) + len(edges)
    word = NUM.get(total_records, str(total_records))
    a = r3["all_plp"]
    ex = r3["excluded"]
    not_plp = sum(v for k, v in ex.items() if k.startswith("classification not P/LP"))
    micro = ex.get("object type: Microsatellite", 0)
    hap = ex.get("object type: Haplotype", 0)
    var = ex.get("object type: Variation", 0)
    noc = ex.get("no c. change on an NM_000492 transcript", 0)
    t5 = m["top10"][0]
    five_share = 100.0 * t5["AF"] / m["F508del_removed_primary"]["total_mass"]
    r5 = rec[t5["uid"]]["germline_classification"]
    lines = [
        "# Reader packet: please check %s records (about 30 minutes; skipping some of Part 2 is fine)" % word,
        "",
        "[Maintainer: this packet is a draft written by the lab's agents. Approve or change it, fill in 'How to reply', and delete this line before sending.]",
        "",
        "For one person outside the lab, such as a geneticist, a genetic counselor or someone who works with variant data. We are not asking you to endorse "
        "anything. We are asking you to look for what we got wrong. This is a draft, and **nothing here counts as a result until you or someone like you has read it**.",
        "",
        "## What this is for, and what we did",
        "Medicines called CFTR modulators act on CFTR protein that is made. We wanted a plain count of how much of the pathogenic variation recorded in ClinVar is "
        "*predicted*, from each record's own notation, to make no protein, so that people working on options for those variants can see how large that part is. "
        "It is a count of database records only.",
        "",
        "A ClinVar search for CFTR records classed pathogenic or likely pathogenic returned %d records. After a fixed set of exclusions (below), %d could be sorted "
        "by a written rule into groups, using only each record's notation and ClinVar's consequence labels. This is our third version of that table: the first two "
        "had defects that we found and fixed, and the history is kept in the repository. We then asked how much each group accounts for in the gnomAD v4.1.2 "
        "population database, measured as the summed allele frequency of the records in each group (we call it 'weight'). One record dominated, so a limit we set "
        "in advance (no more than 15%% of the weight in unclassified records) was exceeded, and we did not interpret the weights. The weight comparison was re-run "
        "twice after code reviews; the conclusion (limit exceeded, one record dominating) did not change, and the details are in `failures.jsonl`." % (r3["records_fetched"], a["total"]),
        "",
        "## What is not in the table",
        "%d of the %d records are left out: %d whose own fetched classification is not pathogenic or likely pathogenic (conflicting, uncertain, benign, drug response and a few others); "
        "%d that ClinVar types as Microsatellite (this includes I507del, which ClinVar writes as a repeat, c.1516ATC[1]); %d haplotype records; %d with no c. change on an NM_000492 transcript; "
        "and %d of another type. Groups A and C therefore leave out the Microsatellite-typed pathogenic records. The record for the poly-T tract (record 1 below) is **included**." % (
            r3["excluded_total"], r3["records_fetched"], not_plp, micro, hap, noc, var),
        "",
        "## What we are not claiming",
        "Nothing about people with cystic fibrosis, who can or cannot take a medicine, or what a group means for treatment. A percentage of ClinVar records is **not** a percentage of people. "
        "gnomAD is mostly people not selected for CF.",
        "",
        "## The rule in plain words (the full text is `done.md` in the repository)",
        "Positions are c. numbers on the transcript NM_000492.4 (the MANE Select transcript), unless a record's title names the older NM_000492.3. "
        "'Stop-gaining' means the same as 'nonsense'. 'Last junction' is the boundary between the second-to-last and last exon, after c.4242.",
        "- **Group A, predicted to make no protein:** a stop-gaining or frameshift change that starts before c.4193 (that is, not in the last exon and not in the 50 bases before the last junction); "
        "a change ClinVar labels splice donor or splice acceptor, meaning the two bases at either end of an intron (these can also cause an in-frame exon skip, which we do not model); "
        "a deletion of whole exons whose coding length is not a multiple of three.",
        "- **Group B, overlap (uncertain):** a stop-gaining or frameshift change that starts at c.4193 or later (it may escape decay and make a shortened protein); "
        "a change 3 to 8 bases inside an intron when ClinVar labels it only 'intron variant' (we read the start of a range only); start-loss or stop-loss; "
        "a whole-exon deletion whose coding length is a multiple of three.",
        "- **Group C, makes protein by consequence:** missense, synonymous (some act through splicing, which we do not model) and small in-frame insertions or deletions. "
        "This includes F508del. 'Makes protein' means a protein is predicted from the consequence label to be made, not that it works.",
        "- **Unclassified:** a leftover group: anything the rules cannot place, shown with the reason.",
        "- When more than one rule applies, A beats B beats C: for example a whole-exon deletion with a splice label is A even if its coding length is a multiple of three. "
        "Records whose consequence labels fall in two different groups are left unclassified.",
        "",
        "## Known gaps in our rule (checking these is welcome)",
        "A whole-exon deletion is recognised only when both ends of the range are written as intron positions. The 3 to 8 base intron rule reads only the start of a range. "
        "We do not check that an intron offset sits next to an exon boundary. 26 notations could not be parsed at all. Records titled under the older transcript NM_000492.3 "
        "(%d included) might number differently from NM_000492.4; none of them is a canonical splice change that we could test against the exon boundaries, so we have not verified this, "
        "and Part 2 includes one so you can check it by hand if you are able." % r3["transcript_versions_in_titles"].get("NM_000492.3", 0),
        "One more detail: a second ClinVar record for the same deletion as F508del (c.1522_1524del, record 4072070, Group C) stays in the set when F508del (record 7105) is set aside; it has no gnomAD row, so it adds no weight.",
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
        "Agreement here says little about the harder parts of the rule; Part 2 is for those. Please open each ClinVar page and tell us whether our group fits the rule above.",
        "",
        "| # | ClinVar record | Our group | gnomAD allele frequency (count of alleles) |",
        "|-|-|-|-|",
    ]
    for i, t in enumerate(m["top10"], 1):
        lines.append("| %d | %s | %s (%s) | %.5f (%d of %d) |" % (
            i, link(t["uid"], t["title"] or ""), t["band"], WORDS.get(t["band"], ""), t["AF"], t["AC"], t["AN"]))
    lines += [
        "",
        "Record 1 alone accounts for %.1f%% of the weight with F508del removed (the whole unclassified group accounts for %.1f%%). In our fetch it is an ordinary record: ClinVar classification "
        "'%s' (%s); ClinVar consequence label '%s'; the rules could not parse its notation. A web snippet, which we have **not** checked, says ClinVar also describes it as a susceptibility variant "
        "with variable penetrance, so a ClinVar 'pathogenic' label for it may not mean what the word suggests. The gnomAD export shows an allele frequency of about 0.029; the snippet said about 3.6%% in genomes, "
        "and we have not explained the difference." % (five_share, m["unclassified_mass_share_primary_joint_filter_pass_only"], r5["description"], r5["review_status"],
                                                     ", ".join(rec[t5["uid"]].get("molecular_consequence_list") or ["none"])),
        "",
        "## Part 2: %d edge cases, drawn by a seeded random sample (seed %d) from parts of the rule that Part 1 does not test" % (len(edges), SEED),
        "Please tell us whether our group is right and whether the rule text, applied by hand, gives the same answer. Skipping some is fine.",
        "",
        "| # | Why it is here | ClinVar record | Our group, and how the rules got there |",
        "|-|-|-|-|",
    ]
    for i, (label, x) in enumerate(edges, 11):
        lines.append("| %d | %s | %s | %s (%s); %s |" % (i, label, link(x["uid"], x["title"]), x["band"], WORDS.get(x["band"], ""), reason_text(x)))
    lines += [
        "",
        "## Questions",
        "1. Is a susceptibility allele such as the poly-T tract variant meaningful in a table that asks about 'makes no protein' versus 'makes protein'?",
        "2. Is our rule for where a stop-gaining or frameshift change escapes decay (the last exon, or within 50 bases of the last junction) a fair rule for CFTR?",
        "3. Do any of the %s records belong in a different group, and why?" % word,
        "4. Is there a standard field or tool we should have used instead of writing this rule?",
        "5. Is anything in this packet misleading, over-claimed, or likely to be misread?",
        "",
        "## How to reply",
        "To be filled in by the lab's maintainer, who chooses and contacts the reader and records where the reply lives. The lab's agents do not contact anyone.",
        "",
        "## Where this came from",
        "ClinVar records fetched on %s (%d records); gnomAD v4.1.2 export (SHA-256 begins %s); scripts and the full history, including two earlier tables that had defects, "
        "are in `benchmarks/gap_map_classifier/` (`results/RESULTS.md`, `done.md`, `failures.jsonl`)." % (
            r3["manifest"]["fetched_on_local"], r3["records_fetched"], m["gnomad_file_sha256"][:16]),
        "",
    ]
    with open(os.path.join(HERE, "READER_PACKET.md"), "w", encoding="utf8") as f:
        f.write("\n".join(lines))


if __name__ == "__main__":
    main()
