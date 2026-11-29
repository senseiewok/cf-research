"""Run the band classifier on the fetched ClinVar records (standard library only).

Usage: python run_classification.py [--inclusion-v2] [--run N]
Refuses to print counts unless the controls pass, the planted defect fails as required, and the
transcript parity holds. Every figure is a count of ClinVar records ("variants"), never people
or allele frequency.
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
MODE = "v2" if "--inclusion-v2" in sys.argv else "v1"
RUN = sys.argv[sys.argv.index("--run") + 1] if "--run" in sys.argv else "1"
NAMED = {"F508del": ("c.1521_1523del", "Phe508del"), "I507del": ("c.1519_1521del", "Ile507del"),
         "W1282X": ("c.3846G>A", "Trp1282Ter"), "G542X": ("c.1624G>T", "Gly542Ter"),
         "R553X": ("c.1657C>T", "Arg553Ter"), "G551D": ("c.1652G>A", "Gly551Asp")}


def run_tests(extra=()):
    return subprocess.run([sys.executable, os.path.join(HERE, "test_band_classifier.py"), *extra],
                          capture_output=True, text=True, cwd=HERE)


def main():
    r = run_tests()
    if r.returncode != 0:
        sys.exit("controls failed; no counts printed:\n" + r.stderr[-800:])
    if run_tests(["--planted-defect"]).returncode == 0:
        sys.exit("planted defect did NOT fail; the controls are not discriminating; no counts printed")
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
        cdna, reason = bc.include(rec, MODE)
        if reason:
            excluded[reason] += 1
            continue
        band, why = bc.classify(tr, cdna, rec.get("molecular_consequence_list") or [], rec.get("obj_type", ""))
        rows.append({
            "uid": uid, "title": rec.get("title"), "cdna": cdna, "band": band, "why": why,
            "reviewed": bc.reviewed(rec), "in_window": bc.in_window(tr, cdna),
            "version": (re.search(r"NM_000492\.\d+", rec.get("title", "")) or [""])[0] if re.search(r"NM_000492\.\d+", rec.get("title", "")) else "",
        })

    # (a) transcript-coordinate check, per transcript version named in the title (addendum 2)
    by_ver = {}
    for x in rows:
        ok = bc.boundary_check(tr, x["cdna"])
        if ok is None:
            continue
        d = by_ver.setdefault(x["version"], {"tested": 0, "mismatches": 0, "examples": []})
        d["tested"] += 1
        if not ok:
            d["mismatches"] += 1
            if len(d["examples"]) < 5:
                d["examples"].append(x["title"])
    # (b) same-transcript consistency only: a title's c. and p. share a transcript, so this cannot
    # detect a version shift; kept as a parsing check
    tested = bad = 0
    for x in rows:
        m = re.match(r"^c\.(\d+)[ACGT]>[ACGT]$", x["cdna"])
        p = re.search(r"\(p\.[A-Za-z]{3}(\d+)", x["title"] or "")
        if m and p and 1 <= int(m.group(1)) <= 4443:
            tested += 1
            bad += math.ceil(int(m.group(1)) / 3) != int(p.group(1))
    tot_t = sum(d["tested"] for d in by_ver.values())
    tot_b = sum(d["mismatches"] for d in by_ver.values())
    unreliable = bool(tot_t and tot_b / tot_t > 0.01)

    named = {}
    for label, (c, prot) in NAMED.items():
        hit = lambda t, cd="": (c == cd) or (prot in (t or ""))  # noqa: E731
        named[label] = {
            "included": [(x["title"], x["band"]) for x in rows if hit(x["title"], x["cdna"])],
            "any_record_with_this_change_or_name": [
                (rec.get("title"), (rec.get("germline_classification") or {}).get("description"), rec.get("obj_type"))
                for rec in records.values() if hit(rec.get("title"))][:4]}

    status = Counter(records[x["uid"]]["germline_classification"].get("review_status") for x in rows)
    unparsable = Counter(re.sub(r"\d+", "N", x["cdna"]) for x in rows if x["band"] == bc.U and x["why"] == "unparsable c. change")
    micro = Counter(r.get("germline_classification", {}).get("description") for r in records.values()
                    if (r.get("obj_type") or "").lower() == "microsatellite")
    unrel_by_ver = {k: bool(d["tested"] and d["mismatches"] / d["tested"] > 0.01) for k, d in by_ver.items()}

    res = {
        "run": RUN, "inclusion_mode": MODE,
        "what": "counts of ClinVar CFTR P/LP records (variants); not people, not allele frequency",
        "manifest": manifest,
        "script_sha256": {n: hashlib.sha256(open(os.path.join(HERE, n), "rb").read()).hexdigest()
                          for n in ("band_classifier.py", "run_classification.py", "test_band_classifier.py")},
        "records_fetched": len(records),
        "excluded": dict(excluded.most_common()),
        "excluded_total": sum(excluded.values()),
        "all_plp": bc.tally(rows),
        "assertion_criteria_or_expert_reviewed": bc.tally([x for x in rows if x["reviewed"]]),
        "whole_exon_rule_banded": sum(1 for x in rows if "whole-exon" in x["why"]),
        "transcript_versions_in_titles": dict(Counter(x["version"] for x in rows)),
        "splice_boundary_check_by_title_version": by_ver,
        "splice_boundary_unreliable_by_version": unrel_by_ver,
        "splice_boundary_unreliable": unreliable,
        "controls_passed": True,
        "review_status_counts_included": dict(status.most_common()),
        "unparsable_patterns": dict(unparsable.most_common()),
        "microsatellite_records_by_classification": dict(micro.most_common()),
        "delins_records_included": sum(1 for x in rows if "delins" in x["cdna"]),
        "same_transcript_codon_consistency": {"tested": tested, "mismatches": bad},
        "in_last_junction_window": sorted(x["cdna"] for x in rows if x["in_window"]),
        "named_alleles": named,
        "mass_comparison": "could_not_test (no gnomAD extract supplied; gnomad is manual access)",
    }
    name = "results_run%s_%s.json" % (RUN, MODE)
    json.dump(res, open(os.path.join(OUT, name), "w", encoding="utf8"), indent=2)
    print(name, json.dumps({k: res[k] for k in ("all_plp", "assertion_criteria_or_expert_reviewed", "excluded_total",
          "whole_exon_rule_banded", "splice_boundary_check_by_title_version", "splice_boundary_unreliable")}, indent=1))


if __name__ == "__main__":
    main()
