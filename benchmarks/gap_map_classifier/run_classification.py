"""Run the band classifier on the fetched ClinVar records (standard library only).

Refuses to print counts unless the controls pass and the transcript parity holds.
Every figure is a count of ClinVar records ("variants"), never people or allele frequency.
"""
import hashlib
import json
import os
import subprocess
import sys
from collections import Counter

import band_classifier as bc

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "out")
OK_CLASS = {"Pathogenic", "Likely pathogenic", "Pathogenic/Likely pathogenic"}
OK_TYPES = {"single nucleotide variant", "deletion", "duplication", "insertion", "indel"}
CONTROL_ALLELES = ["c.3846G>A", "c.1624G>T", "c.1657C>T", "c.1521_1523del", "c.1519_1521del", "c.1652G>A"]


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
        vs = (rec.get("variation_set") or [{}])[0]
        cdna = vs.get("cdna_change", "")
        if "NM_000492.4" not in rec.get("title", "") or not cdna.startswith("c."):
            excluded["no c. change on NM_000492.4"] += 1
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
        "in_last_junction_window": sorted([x["cdna"] for x in rows if x["in_window"]]),
        "control_alleles_found_in_clinvar": {
            a: [(x["title"], x["band"]) for x in rows if x["cdna"] == a] for a in CONTROL_ALLELES},
        "mass_comparison": "could_not_test (no gnomAD extract supplied; gnomad is manual access)",
    }
    json.dump(res, open(os.path.join(OUT, "results.json"), "w", encoding="utf8"), indent=2)
    print(json.dumps({k: v for k, v in res.items() if k != "script_sha256"}, indent=2))


if __name__ == "__main__":
    main()
