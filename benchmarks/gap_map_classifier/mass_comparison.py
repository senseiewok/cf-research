"""gnomAD mass comparison for the CFTR band classifier (standard library only).

Implements done.md Addendum 3 and 3b. Usage:
    python mass_comparison.py <gnomad_csv> [--inclusion-v2]
Allele-frequency mass of ClinVar P/LP records by band. Not people, not CF cases.
The gnomAD file is read from outside the repo and is never copied or committed; its
SHA-256 is recorded. Stops (and writes the reason) on any pre-registered stop condition.
"""
import csv
import hashlib
import json
import math
import os
import random
import re
import sys

import band_classifier as bc

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "out")
SEED = 20261129
RESAMPLES = 10000
PLP = {"Pathogenic", "Likely pathogenic", "Pathogenic/Likely pathogenic"}
F508DEL_UID = "7105"
EXPORT_FLANK = 75
BANDS = ("A", "B", "C", bc.U)
CAVEAT = ("Band C mass includes alleles with variable penetrance, and gnomAD is mostly people not selected for CF "
          "and is European-heavy; this table cannot be compared with registry genotype shares or eligibility "
          "figures, and is not people with CF.")


class Stop(Exception):
    pass


# ----------------------------------------------------------------- helpers

def outside_export(tr, cdna):
    """True if the change lies where the gnomAD browser export shows no rows (beyond 75 nt of coding sequence)."""
    ch = bc.parse_change(tr, cdna)
    if ch is None:
        return False
    if abs(ch["start_off"]) > EXPORT_FLANK:
        return True
    b = ch["start_base"]
    if b.startswith("*"):
        return int(b[1:]) > EXPORT_FLANK
    return int(b) < -EXPORT_FLANK


REQUIRED = ("ClinVar Variation ID", "ClinVar Germline Classification", "Allele Frequency", "Allele Count",
            "Allele Number", "Filters - joint")


def num(g, key):
    """Finite number from a gnomAD row, or Stop."""
    raw = g.get(key)
    try:
        v = float(raw) if raw not in (None, "") else 0.0
    except ValueError:
        raise Stop("non-numeric value %r in column %s" % (raw, key))
    if not math.isfinite(v):
        raise Stop("non-finite value %r in column %s" % (raw, key))
    return v


def passes(g):
    """Joint filter condition (Addendum 3b): the cap and coverage use variants passing the joint filter."""
    return g is None or (g.get("Filters - joint") or "PASS") in ("PASS", "")


def shares(recs, removed=frozenset()):
    """Band shares of count and of mass over recs minus removed uids, in percent."""
    use = [r for r in recs if r["uid"] not in removed]
    n = len(use)
    tot = sum(r["mass"] for r in use)
    cnt = {b: 100.0 * sum(1 for r in use if r["band"] == b) / n if n else 0.0 for b in BANDS}
    mas = {b: 100.0 * sum(r["mass"] for r in use if r["band"] == b) / tot if tot else 0.0 for b in BANDS}
    return cnt, mas, n, tot


def d_value(recs, removed=frozenset()):
    cnt, mas, _, tot = shares(recs, removed)
    return cnt["A"] - mas["A"] if tot else float("nan")


def carried_by_single_record(recs, removed, dfn=None):
    """Addendum 3b: True if removing any single record moves D across 15 points (every record is checked)."""
    dfn = dfn or d_value
    base = dfn(recs, removed)
    if base != base:
        return True
    return any((dfn(recs, removed | {r["uid"]}) >= 15) != (base >= 15)
               for r in recs if r["uid"] not in removed)


def poisson(lam, rng):
    if lam <= 0:
        return 0
    if lam > 30:
        return max(0, int(round(rng.gauss(lam, math.sqrt(lam)))))
    L, k, p = math.exp(-lam), 0, 1.0
    while True:
        p *= rng.random()
        if p <= L:
            return k
        k += 1


def pct(xs, q):
    xs = sorted(xs)
    i = (len(xs) - 1) * q
    lo, hi = int(math.floor(i)), int(math.ceil(i))
    return xs[lo] + (xs[hi] - xs[lo]) * (i - lo)


# ------------------------------------------------------------------ core

def analyse(rows, gn_rows, tr, resamples=RESAMPLES, fetched=None):
    """rows: list of dict(uid, title, cdna, band). gn_rows: list of csv dict rows from the gnomAD export."""
    if not gn_rows:
        raise Stop("the gnomAD file has no rows")
    missing = [c for c in REQUIRED if c not in gn_rows[0]]
    if missing:
        raise Stop("columns missing from the gnomAD file: %s" % missing)
    by_id = {}
    for g in gn_rows:
        vid = (g.get("ClinVar Variation ID") or "").strip()
        if vid:
            by_id.setdefault(vid, []).append(g)
    inc = {r["uid"] for r in rows}
    # integrity: gnomAD rows tagged P/LP by gnomAD itself must match an included uid... of the fetched set
    plp_ids = [vid for vid, gs in by_id.items() if any((g.get("ClinVar Germline Classification") or "") in PLP for g in gs)]
    fetched = set(fetched) if fetched is not None else set(inc)   # Addendum 3b: match against fetched uids
    matched = [v for v in plp_ids if v in fetched]
    match_rate = len(matched) / len(plp_ids) if plp_ids else 0.0
    out = {"gnomad_plp_tagged_rows": len(plp_ids), "gnomad_plp_tagged_matched_to_fetched": len(matched),
           "match_rate": match_rate}
    if not plp_ids or match_rate < 0.90:
        raise Stop("integrity check failed: %d of %d gnomAD P/LP-tagged ids match a fetched record (%.1f%% < 90%%)"
                   % (len(matched), len(plp_ids), 100 * match_rate))
    max_an = max((num(g, "Allele Number") for g in gn_rows), default=0.0)
    recs, zero = [], {"outside_export_window": 0, "inside_window_absent": 0, "allele_count_zero": 0}
    low_an_rows = low_an_af = 0
    for r in rows:
        gs = by_id.get(r["uid"], [])
        if len(gs) > 1:
            raise Stop("duplicate gnomAD rows for included uid %s" % r["uid"])
        d = dict(r, mass=0.0, ac=0.0, an=0.0, g=gs[0] if gs else None)
        if gs:
            g = gs[0]
            d["ac"] = num(g, "Allele Count")
            d["an"] = num(g, "Allele Number")
            d["mass"] = num(g, "Allele Frequency")
            if d["an"] == 0 and d["mass"] > 0:
                raise Stop("uid %s has Allele Frequency > 0 but Allele Number 0" % r["uid"])
            if d["an"] and abs(d["mass"] - d["ac"] / d["an"]) > 1e-6:
                raise Stop("uid %s: exported Allele Frequency differs from AC/AN by more than 1e-6" % r["uid"])
            if d["ac"] == 0:
                zero["allele_count_zero"] += 1
            if max_an and d["an"] < 0.5 * max_an:
                low_an_rows += 1
                low_an_af += d["mass"]
        else:
            zero["outside_export_window" if outside_export(tr, r["cdna"]) else "inside_window_absent"] += 1
        recs.append(d)
    out.update({"records": len(recs), "records_with_gnomad_row": sum(1 for r in recs if r["g"]), "zero_mass_groups": zero,
                "rows_AN_below_half_of_max": low_an_rows, "their_summed_AF": low_an_af,
                "non_PASS_joint_filter_rows_joined": sum(1 for r in recs if r["g"] and (r["g"].get("Filters - joint") or "PASS") not in ("PASS", ""))})
    # coverage: gnomAD P/LP-tagged mass outside the included set
    cov_in = sum(r["mass"] for r in recs if passes(r["g"]))
    cov_out = sum(num(g, "Allele Frequency") for vid, gs in by_id.items() if vid not in inc
                  for g in gs if (g.get("ClinVar Germline Classification") or "") in PLP and passes(g))
    out["coverage"] = {"mass_of_included_records": cov_in, "mass_of_gnomad_PLP_tagged_outside_included_set": cov_out}
    # primary and concentration
    rem0 = frozenset({F508DEL_UID})
    out["F508del_uid_in_records"] = any(r["uid"] == F508DEL_UID for r in recs)
    cnt_i, mas_i, n_i, _ = shares(recs)
    cnt_p, mas_p, n_p, tot_p = shares(recs, rem0)
    out["F508del_included"] = {"n": n_i, "count_share": cnt_i, "mass_share": mas_i}
    out["F508del_removed_primary"] = {"n": n_p, "count_share": cnt_p, "mass_share": mas_p, "total_mass": tot_p}
    if not any(r["uid"] == F508DEL_UID for r in recs):
        raise Stop("the F508del record (uid %s) is not among the included records" % F508DEL_UID)
    if not tot_p or n_p == 0:
        raise Stop("no allele-frequency mass among the primary records; nothing to compare")
    base_d = d_value(recs, rem0)
    out["D_primary"] = base_d
    diffs = [abs(r["mass"] - r["ac"] / r["an"]) for r in recs if r["g"] and r["an"]]
    out["AF_column_vs_AC_over_AN_max_abs_diff"] = max(diffs) if diffs else 0.0
    top = sorted([r for r in recs if r["uid"] not in rem0], key=lambda r: -r["mass"])
    out["top10"] = [{"uid": r["uid"], "band": r["band"], "title": r["title"], "AF": r["mass"], "AC": r["ac"], "AN": r["an"]}
                    for r in top[:10]]
    loo = {r["uid"]: d_value(recs, rem0 | {r["uid"]}) for r in top[:5]}
    out["D_leave_one_out_top5"] = loo
    out["D_top_k_removed"] = {str(k): d_value(recs, rem0 | {r["uid"] for r in top[:k]}) for k in (1, 3, 5)}
    # Addendum 3b: any single record, not only the top five
    carried = carried_by_single_record(recs, rem0)
    out["carried_by_named_alleles"] = carried
    out["carried_checked_records"] = len(top)
    # reading rule: remove top 5 from both sides
    rem5 = rem0 | {r["uid"] for r in top[:5]}
    cnt5, mas5, n5, tot5 = shares(recs, rem5)
    _, mas_pass, _, tot_pass = shares([r for r in recs if passes(r["g"])], rem0)
    if not tot_pass or not math.isfinite(tot_pass):
        raise Stop("no allele-frequency mass passes the joint filter; the cap cannot be evaluated")
    cap_share = mas_pass[bc.U]
    out["unclassified_mass_share_primary"] = mas_p[bc.U]
    out["unclassified_mass_share_primary_joint_filter_pass_only"] = cap_share
    out["unclassified_cap_exceeded"] = bool(cap_share > 15.0)       # the cap uses variants passing the joint filter
    if carried:
        verdict = "not interpreted: carried by named alleles"
    elif out["unclassified_cap_exceeded"]:
        verdict = "not interpreted: unclassified-mass cap exceeded"
    else:
        verdict = "within 10 points" if abs(cnt5["A"] - mas5["A"]) <= 10 else "more than 10 points apart"
    out["reading_rule"] = {"removed_top5_plus_F508del": sorted(rem5), "A_count_share": cnt5["A"], "A_mass_share": mas5["A"],
                           "abs_gap_points": abs(cnt5["A"] - mas5["A"]), "n": n5, "verdict": verdict}
    # per ancestry
    groups = sorted({m.group(1) for k in (gn_rows[0].keys() if gn_rows else []) for m in [re.match(r"^Allele Count (.+)$", k)] if m})
    def per_group(drop_f508):
        per = {}
        for gname in groups:
            use_g = [r for r in recs if r["g"] and not (drop_f508 and r["uid"] == F508DEL_UID)]
            tot_ac = sum(float(r["g"].get("Allele Count " + gname) or 0) for r in use_g)
            if tot_ac < 20:
                per[gname] = "too few alleles"
                continue
            m_by = {b: 0.0 for b in BANDS}
            for r in use_g:
                an = float(r["g"].get("Allele Number " + gname) or 0)
                if an:
                    m_by[r["band"]] += float(r["g"].get("Allele Count " + gname) or 0) / an
            t = sum(m_by.values())
            per[gname] = {b: (100.0 * v / t if t else 0.0) for b, v in m_by.items()}
        return per
    out["per_ancestry_mass_share_F508del_removed"] = per_group(True)
    out["per_ancestry_mass_share_F508del_included"] = per_group(False)
    # Poisson resample of allele counts (count share fixed)
    rng = random.Random(SEED)
    ds = []
    use = [r for r in recs if r["uid"] not in rem0]
    n_use = len(use)
    if n_use == 0:
        raise Stop("no records after removing F508del")
    a_count = 100.0 * sum(1 for r in use if r["band"] == "A") / n_use
    for _ in range(resamples):
        tot = a_mass = 0.0
        for r in use:
            if r["an"]:
                af = poisson(r["ac"], rng) / r["an"]
                tot += af
                if r["band"] == "A":
                    a_mass += af
        ds.append(a_count - 100.0 * a_mass / tot if tot else float("nan"))
    ds = [x for x in ds if x == x]
    if not ds:
        raise Stop("every resample had zero mass")
    out["D_primary_poisson_interval_gnomad_count_error_only"] = {"low": pct(ds, 0.025), "high": pct(ds, 0.975),
                                                                 "resamples": len(ds), "seed": SEED}
    out["caveat"] = CAVEAT
    return out


def build_rows(records, tr, mode="v2"):
    rows = []
    for uid, rec in sorted(records.items(), key=lambda kv: int(kv[0])):
        cdna, reason = bc.include(rec, mode)
        if reason:
            continue
        band, why = bc.classify(tr, cdna, rec.get("molecular_consequence_list") or [], rec.get("obj_type", ""))
        rows.append({"uid": uid, "title": rec.get("title"), "cdna": cdna, "band": band, "why": why})
    return rows


def main():
    path = sys.argv[1]
    stale = os.path.join(HERE, "results", "mass_comparison_run4.json")
    if os.path.exists(stale):
        os.replace(stale, stale + ".previous")      # a failed run must not leave a stale result to be reported
    sha = hashlib.sha256(open(path, "rb").read()).hexdigest()
    tr = bc.Transcript(*bc.parse_genbank_exons(open(os.path.join(OUT, "NM_000492.4.gb"), encoding="utf8").read()))
    records = json.load(open(os.path.join(OUT, "clinvar_cftr_plp.json"), encoding="utf8"))
    rows = build_rows(records, tr)
    prev = json.load(open(os.path.join(HERE, "results", "results_run3_v2_inclusion.json"), encoding="utf8"))["all_plp"]
    now = bc.tally(rows)
    if {k: now[k] for k in "ABC"} != {k: prev[k] for k in "ABC"} or now["total"] != prev["total"]:
        raise SystemExit("band tally differs from run 3; stopping")
    gn = list(csv.DictReader(open(path, encoding="utf-8-sig", newline="")))
    res = {"gnomad_file_sha256": sha, "gnomad_release": "v4.1.2 (from the file name)", "gnomad_rows": len(gn),
           "script_sha256": hashlib.sha256(open(__file__, "rb").read()).hexdigest(),
           "what": "allele-frequency mass of ClinVar CFTR P/LP records by band; not people, not CF cases"}
    try:
        res.update(analyse(rows, gn, tr, fetched=set(records)))
        res["status"] = "ran"
    except Stop as e:
        res["status"] = "stopped"
        res["stop_reason"] = str(e)
    except Exception as e:  # noqa: BLE001
        res["status"] = "crashed"
        res["stop_reason"] = "%s: %s" % (type(e).__name__, e)
    json.dump(res, open(os.path.join(HERE, "results", "mass_comparison_run4.json"), "w", encoding="utf8"), indent=2)
    print(json.dumps({k: v for k, v in res.items() if k in ("status", "stop_reason", "match_rate", "records",
                      "records_with_gnomad_row", "zero_mass_groups", "D_primary", "reading_rule", "carried_by_named_alleles",
                      "unclassified_cap_exceeded", "AF_column_vs_AC_over_AN_max_abs_diff")}, indent=1))


if __name__ == "__main__":
    main()
