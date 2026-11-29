"""Run the band classifier on the fetched ClinVar records (standard library only).

Refuses to print counts unless the controls pass and the transcript parity holds.
Every figure is a count of ClinVar records ("variants"), never people or allele frequency.
"""
import hashlib
import json
import math
import os
import re
import subprocess
import sys
from collections import Counter

import band_classifier as bc

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "out")
OK_CLASS = {"Pathogenic", "Likely pathogenic", "Pathogenic/Likely pathogenic"}
OK_TYPES = {"single nucleotide variant", "deletion", "duplication", "insertion", "indel"}
CONTROL_ALLELES = ["c.3846G>A", "c.1624G>T", "c.1657C>T", "c.1521_1523del", "c.1519_1521del", "c.1652G>A"]


MODE = "v2" if "--inclusion-v2" in sys.argv else "v1"


def get_cdna(rec):
    """v1: frozen rule. v2 (addendum 1): any NM_000492.x title; cdna_change, else the title."""
    vs = (rec.get("variation_set") or [{}])[0]
    cdna = vs.get("cdna_change", "")
    title = rec.get("title", "")
    if MODE == "v1":
        return cdna if "NM_000492.4" in title and cdna.startswith("c.") else ""
    if not re.search(r"NM_000492\.\d+", title):
        return ""
    if cdna.startswith("c."):
        return cdna
    m = re.search(r":(c\.\S+)", title)
    return m.group(1) if m else ""


def main():
    r = subprocess.run([sys.executable, os.path.join(HERE, "test_band_classifier.py")],
                       capture_output=True, text=True, cwd=HERE)
    if r.returncode != 0:
        sys.exit("controls failed; no counts printed:\n" + r.stderr[-800:])
    gb = open(os.path.join(OUT, "NM_000492.4.gb"), encoding="utf8").read()
    tr = bc.Transcript(*bc.parse_genbank_exons(gb))
    problems = tr.check_parity()
    if problems:
        sys.exit("transcript parity failed: " + "; ".join(problems))
    records = json.load(open(os.path.join(OUT, "clinvar_cftr_plp.json"), encoding="utf8"))
    manifest = json.load(open(os.path.join(OUT, "manifest.json"), encoding="utf8"))

    excluded = Counter()
    rows = []
    for uid, rec in sorted(records.items(), key=lambda kv: int(kv[0])):
        gc = rec.get("germline_classification", {})
        if gc.get("description") not in OK_CLASS:
            excluded["classification not P/LP: %s" % gc.get("description")] += 1
            continue
        cdna = get_cdna(rec)
        if not cdna:
            excluded["no c. change on an NM_000492 transcript"] += 1
            continue
        if (rec.get("obj_type") or "").lower() not in OK_TYPES:
            excluded["object type: %s" % rec.get("obj_type")] += 1
            continue
        terms = rec.get("molecular_consequence_list") or []
        band, why = bc.classify(tr, cdna, terms, rec.get("obj_type", ""))
        rows.append({
            "uid": uid, "title": rec.get("title"), "cdna": cdna, "terms": terms, "band": band, "why": why,
            "criteria_provided": "criteria provided" in (gc.get("review_status") or ""),
            "in_window": bc.in_window(tr, cdna),
        })

    # independent codon check (addendum 1): ceil(c/3) must equal the protein position
    tested = bad = 0
    bad_examples = []
    for x in rows:
        m = re.match(r"^c\.(\d+)[ACGT]>[ACGT]$", x["cdna"])
        p = re.search(r"\(p\.[A-Za-z]{3}(\d+)", x["title"] or "")
        if m and p and 1 <= int(m.group(1)) <= 4443:
            tested += 1
            if math.ceil(int(m.group(1)) / 3) != int(p.group(1)):
                bad += 1
                if len(bad_examples) < 5:
                    bad_examples.append(x["title"])
    versions = Counter(re.search(r"NM_000492\.\d+", x["title"] or "").group(0) for x in rows)

    def tally(sub):
        c = Counter(x["band"] for x in sub)
        un = Counter(x["why"] for x in sub if x["band"] == bc.U)
        return {"A": c["A"], "B": c["B"], "C": c["C"], "unclassified": c[bc.U],
                "unclassified_by_reason": dict(un.most_common()), "total": len(sub)}

    res = {
        "what": "counts of ClinVar CFTR P/LP records (variants); not people, not allele frequency",
        "manifest": manifest,
        "script_sha256": {n: hashlib.sha256(open(os.path.join(HERE, n), "rb").read()).hexdigest()
                          for n in ("band_classifier.py", "run_classification.py", "test_band_classifier.py")},
        "records_fetched": len(records),
        "excluded": dict(excluded.most_common()),
        "all_plp": tally(rows),
        "criteria_provided_only": tally([x for x in rows if x["criteria_provided"]]),
        "inclusion_mode": MODE,
        "transcript_versions_in_titles": dict(versions),
        "codon_check": {"tested": tested, "mismatches": bad, "examples": bad_examples},
        "in_last_junction_window": sorted([x["cdna"] for x in rows if x["in_window"]]),
        "control_alleles_found_in_clinvar": {
            a: [(x["title"], x["band"]) for x in rows if x["cdna"] == a] for a in CONTROL_ALLELES},
        "mass_comparison": "could_not_test (no gnomAD extract supplied; gnomad is manual access)",
    }
    json.dump(res, open(os.path.join(OUT, "results_%s.json" % MODE), "w", encoding="utf8"), indent=2)
    print(json.dumps({k: v for k, v in res.items() if k != "script_sha256"}, indent=2))


if __name__ == "__main__":
    main()
