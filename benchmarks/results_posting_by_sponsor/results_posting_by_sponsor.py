#!/usr/bin/env python3
"""PRED-0019: results posting by lead-sponsor class in US drug trials for Cystic Fibrosis.

Rules, arms, thresholds and controls are fixed in done.md (committed before any fetch).

  --controls   run the positive controls only
  --fetch      run the controls, then the one paged API v2 search; write the stripped fixture
  --check      run the controls, evaluate the frozen fixture, compare with results_2026-11-29.json
  --write      like --check but (re)write results_2026-11-29.json

ClinicalTrials.gov does not evaluate safety or efficacy; listing on the registry does not denote
government endorsement.
"""
from __future__ import annotations

import argparse
import datetime as dt
import hashlib
import json
import math
import sys
import urllib.parse
from fractions import Fraction
from pathlib import Path

HERE = Path(__file__).resolve().parent
REPO_ROOT = HERE.parents[1]
DONE = HERE / "done.md"
FIXTURE = HERE / "results_posting_fixture_2026-11-29.json"
RESULTS = HERE / "results_2026-11-29.json"
NLM = ("ClinicalTrials.gov does not evaluate safety or efficacy; listing on the registry does not "
       "denote government endorsement.")
Z = 1.959963984540054
ALPHA = Fraction(1, 20)
MIN_ARM = 10
DATE_LO = dt.date(2017, 1, 18)
DATE_HI = dt.date(2024, 6, 30)
PHASE_SETS = {frozenset({"PHASE2"}), frozenset({"PHASE3"}), frozenset({"PHASE2", "PHASE3"}), frozenset({"PHASE4"})}
STATUSES = {"COMPLETED", "TERMINATED"}
QUERY = {
    "query.cond": "cystic fibrosis",
    "filter.advanced": ('AREA[StudyType]INTERVENTIONAL AND AREA[LocationCountry]"United States" '
                        "AND AREA[PrimaryCompletionDate]RANGE[2017-01-01,2024-06-30]"),
    # done.md named 1000; the evidence Client refuses bodies over 5 MB, so 1000 full records were refused
    # before any study was read. Page size changes transport only (see failures.jsonl, entry dated 2026-11-28 host-local).
    "pageSize": "50",
}


class BenchmarkError(Exception):
    pass


def sha256_lf(path: Path) -> str:
    return hashlib.sha256(path.read_bytes().replace(b"\r\n", b"\n")).hexdigest()


# ---------- statistics ----------

def fisher_one_sided(k1: int, n1: int, k2: int, n2: int) -> Fraction:
    """P(X >= k1) where X ~ Hypergeometric(total=n1+n2, successes=k1+k2, draws=n1)."""
    total, succ = n1 + n2, k1 + k2
    denom = math.comb(total, n1)
    hi = min(n1, succ)
    num = sum(math.comb(succ, x) * math.comb(total - succ, n1 - x) for x in range(k1, hi + 1))
    return Fraction(num, denom)


def wilson(k: int, n: int) -> tuple[float, float]:
    p = k / n
    d = 1 + Z * Z / n
    c = p + Z * Z / (2 * n)
    h = Z * math.sqrt(p * (1 - p) / n + Z * Z / (4 * n * n))
    return (c - h) / d, (c + h) / d


def newcombe(k1: int, n1: int, k2: int, n2: int) -> tuple[float, float]:
    l1, u1 = wilson(k1, n1)
    l2, u2 = wilson(k2, n2)
    p1, p2 = k1 / n1, k2 / n2
    diff = p1 - p2
    return (diff - math.sqrt((p1 - l1) ** 2 + (u2 - p2) ** 2),
            diff + math.sqrt((u1 - p1) ** 2 + (p2 - l2) ** 2))


# ---------- membership ----------

def parse_date(text: str | None) -> dt.date | None:
    if not text:
        return None
    parts = text.split("-")
    if len(parts) == 2:
        return dt.date(int(parts[0]), int(parts[1]), 1)
    if len(parts) == 3:
        return dt.date(int(parts[0]), int(parts[1]), int(parts[2]))
    raise BenchmarkError(f"unparseable date {text!r}")


def exclusion_reason(rec: dict) -> str | None:
    """Return None when the record meets all seven rules, else the first failing rule."""
    if rec.get("studyType") != "INTERVENTIONAL":
        return "r1_not_interventional"
    if not any("cystic fibrosis" in str(c).casefold() for c in rec.get("conditions") or []):
        return "r2_condition"
    if frozenset(rec.get("phases") or []) not in PHASE_SETS:
        return "r3_phase"
    if rec.get("overallStatus") not in STATUSES:
        return "r4_status"
    d = parse_date(rec.get("primaryCompletionDate"))
    if d is None:
        return "r5_date_missing"
    if not (DATE_LO <= d <= DATE_HI):
        return "r5_date_range"
    if "United States" not in (rec.get("countries") or []):
        return "r6_no_us_site"
    fda = rec.get("isFdaRegulatedDrug")
    if fda is None:
        return "r7_fda_flag_missing"
    if fda is not True:
        return "r7_fda_flag_false"
    return None


def arm_of(rec: dict) -> str:
    return "INDUSTRY" if rec.get("leadSponsorClass") == "INDUSTRY" else "OTHER"


# ---------- positive controls ----------

def run_controls() -> list[str]:
    out = []
    if fisher_one_sided(3, 3, 0, 3) != Fraction(1, 20):
        raise BenchmarkError("control 1a: Fisher 3/3 vs 0/3 != 1/20")
    if not fisher_one_sided(5, 10, 5, 10) > Fraction(1, 2):
        raise BenchmarkError("control 1b: Fisher 5/10 vs 5/10 not > 0.5")
    out.append("PASS control 1: Fisher 3/3 vs 0/3 = 1/20; 5/10 vs 5/10 > 0.5")
    lo, hi = newcombe(56, 70, 48, 80)
    if (round(lo, 4), round(hi, 4)) != (0.0524, 0.3339):
        raise BenchmarkError(f"control 2: Newcombe 56/70 vs 48/80 gave {lo:.6f}, {hi:.6f}")
    out.append(f"PASS control 2: Newcombe-Wilson 56/70 vs 48/80 = ({lo:.4f}, {hi:.4f})")
    good = {"nctId": "NCT00000000", "studyType": "INTERVENTIONAL", "conditions": ["Cystic Fibrosis"],
            "phases": ["PHASE3"], "overallStatus": "COMPLETED", "primaryCompletionDate": "2020-05-01",
            "leadSponsorClass": "INDUSTRY", "isFdaRegulatedDrug": True, "hasResults": True,
            "countries": ["United States", "Canada"]}
    planted = {
        "r1_not_interventional": {"studyType": "OBSERVATIONAL"},
        "r2_condition": {"conditions": ["Bronchiectasis"]},
        "r3_phase": {"phases": ["PHASE1", "PHASE2"]},
        "r4_status": {"overallStatus": "WITHDRAWN"},
        "r5_date_missing": {"primaryCompletionDate": None},
        "r5_date_range": {"primaryCompletionDate": "2017-01-17"},
        "r6_no_us_site": {"countries": ["Canada"]},
        "r7_fda_flag_missing": {"isFdaRegulatedDrug": None},
        "r7_fda_flag_false": {"isFdaRegulatedDrug": False},
    }
    if exclusion_reason(good) is not None:
        raise BenchmarkError("control 3: passing record excluded")
    for want, patch in planted.items():
        got = exclusion_reason({**good, **patch})
        if got != want:
            raise BenchmarkError(f"control 3: planted {want} gave {got}")
    if exclusion_reason({**good, "primaryCompletionDate": "2017-01"}) != "r5_date_range":
        raise BenchmarkError("control 3: month-only 2017-01 should read as 2017-01-01 and fall out")
    if exclusion_reason({**good, "primaryCompletionDate": "2024-06"}) is not None:
        raise BenchmarkError("control 3: month-only 2024-06 should read as 2024-06-01 and stay in")
    out.append(f"PASS control 3: {len(planted)} planted exclusions and 1 inclusion classified correctly")
    return out


# ---------- fetch ----------

def strip(study: dict) -> dict:
    ps = study.get("protocolSection") or {}
    ident = ps.get("identificationModule") or {}
    status = ps.get("statusModule") or {}
    design = ps.get("designModule") or {}
    sponsor = (ps.get("sponsorCollaboratorsModule") or {}).get("leadSponsor") or {}
    oversight = ps.get("oversightModule") or {}
    locs = (ps.get("contactsLocationsModule") or {}).get("locations") or []
    countries = sorted({str(l.get("country")) for l in locs if isinstance(l, dict) and l.get("country")})
    return {
        "nctId": ident.get("nctId"),
        "studyType": design.get("studyType"),
        "conditions": list((ps.get("conditionsModule") or {}).get("conditions") or []),
        "phases": list(design.get("phases") or []),
        "overallStatus": status.get("overallStatus"),
        "primaryCompletionDate": (status.get("primaryCompletionDateStruct") or {}).get("date"),
        "leadSponsorClass": sponsor.get("class"),
        "isFdaRegulatedDrug": oversight.get("isFdaRegulatedDrug"),
        "hasResults": study.get("hasResults"),
        "countries": countries,
    }


def fetch(evidence_scripts: Path) -> dict:
    sys.path.insert(0, str(evidence_scripts))
    from evidence.http import Client  # type: ignore
    from evidence.record import Status  # type: ignore
    client = Client()
    records, token, pages = [], None, 0
    while True:
        params = dict(QUERY)
        if token:
            params["pageToken"] = token
        resp = client.get("clinicaltrials-gov", "studies", params=params)
        url = urllib.parse.urlparse(str(getattr(resp, "url", "")))
        if url.scheme != "https" or url.hostname != "clinicaltrials.gov":
            raise BenchmarkError(f"unexpected upstream URL {getattr(resp, 'url', None)!r}")
        if resp.status != Status.FOUND or not isinstance(resp.data, dict):
            raise BenchmarkError(f"page {pages + 1}: non-FOUND response {resp.status!r}")
        pages += 1
        records.extend(strip(s) for s in resp.data.get("studies") or [])
        token = resp.data.get("nextPageToken")
        if not token:
            break
    ids = [r["nctId"] for r in records]
    if len(ids) != len(set(ids)):
        raise BenchmarkError("duplicate nctId across pages")
    return {
        "source": "clinicaltrials-gov (ClinicalTrials.gov API v2, GET studies)",
        "query": QUERY,
        "fetched_on_utc": dt.datetime.now(dt.timezone.utc).isoformat(timespec="seconds"),
        "pages": pages,
        "done_sha256": sha256_lf(DONE),
        "nlm_disclaimer": NLM,
        "studies": sorted(records, key=lambda r: r["nctId"]),
    }


# ---------- evaluate ----------

def evaluate(fixture: dict) -> dict:
    excluded: dict[str, int] = {r: 0 for r in ("r1_not_interventional", "r2_condition", "r3_phase", "r4_status",
                                               "r5_date_missing", "r5_date_range", "r6_no_us_site",
                                               "r7_fda_flag_missing", "r7_fda_flag_false")}
    arms: dict[str, list[dict]] = {"INDUSTRY": [], "OTHER": []}
    other_classes: dict[str, int] = {}
    phase12 = 0
    for rec in fixture["studies"]:
        why = exclusion_reason(rec)
        if why:
            excluded[why] = excluded.get(why, 0) + 1
            if why == "r3_phase" and frozenset(rec.get("phases") or []) == frozenset({"PHASE1", "PHASE2"}):
                phase12 += 1
            continue
        arm = arm_of(rec)
        arms[arm].append(rec)
        if arm == "OTHER":
            c = str(rec.get("leadSponsorClass"))
            other_classes[c] = other_classes.get(c, 0) + 1
    n_ind, n_oth = len(arms["INDUSTRY"]), len(arms["OTHER"])
    k_ind = sum(1 for r in arms["INDUSTRY"] if r.get("hasResults") is True)
    k_oth = sum(1 for r in arms["OTHER"] if r.get("hasResults") is True)
    res = {
        "prediction_id": "PRED-0019",
        "done_sha256": sha256_lf(DONE),
        "fixture_sha256": sha256_lf(FIXTURE),
        "downloaded": len(fixture["studies"]),
        "excluded_by_rule": dict(sorted(excluded.items())),
        "excluded_phase1_phase2": phase12,
        "industry": {"n": n_ind, "with_results": k_ind,
                     "ncts": sorted(r["nctId"] for r in arms["INDUSTRY"])},
        "other": {"n": n_oth, "with_results": k_oth, "lead_sponsor_classes": dict(sorted(other_classes.items())),
                  "ncts": sorted(r["nctId"] for r in arms["OTHER"])},
        "nlm_disclaimer": NLM,
    }
    if n_ind < MIN_ARM or n_oth < MIN_ARM:
        res["outcome"] = "could not test: too few trials"
        return res
    p_ind, p_oth = Fraction(k_ind, n_ind), Fraction(k_oth, n_oth)
    fp = fisher_one_sided(k_ind, n_ind, k_oth, n_oth)
    lo, hi = newcombe(k_ind, n_ind, k_oth, n_oth)
    crit = {
        "direction": p_ind > p_oth,
        "fisher_below_0_05": fp < ALPHA,
        "newcombe_lower_above_0": lo > 0,
    }
    res.update({
        "p_industry": round(float(p_ind), 6),
        "p_other": round(float(p_oth), 6),
        "risk_difference": round(float(p_ind - p_oth), 6),
        "fisher_one_sided": f"{fp.numerator}/{fp.denominator}",
        "fisher_one_sided_float": float(fp),
        "newcombe_wilson_95": [round(lo, 9), round(hi, 9)],
        "criteria": crit,
        "outcome": "supported" if all(crit.values()) else "refuted",
    })
    return res


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    g = ap.add_mutually_exclusive_group(required=True)
    g.add_argument("--controls", action="store_true")
    g.add_argument("--fetch", action="store_true")
    g.add_argument("--check", action="store_true")
    g.add_argument("--write", action="store_true")
    ap.add_argument("--evidence-scripts", type=Path, default=None,
                    help="cf-evidence-loop scripts folder (default: the cf-skills checkout beside this repo)")
    args = ap.parse_args()
    if args.evidence_scripts is None:
        rel = Path("cf-skills") / ".claude" / "skills" / "cf-evidence-loop" / "scripts"
        cands = [p / rel for p in (REPO_ROOT.parent, REPO_ROOT.parents[2])]
        args.evidence_scripts = next((c for c in cands if c.is_dir()), cands[0])
    try:
        for line in run_controls():
            print(line)
        if args.controls:
            return 0
        if args.fetch:
            if FIXTURE.exists():
                raise BenchmarkError(f"{FIXTURE.name} already exists; the stopping rule allows one fetch")
            fx = fetch(args.evidence_scripts)
            FIXTURE.write_text(json.dumps(fx, indent=1, ensure_ascii=False) + "\n", encoding="utf-8", newline="\n")
            print(f"WROTE {FIXTURE.name}: {len(fx['studies'])} studies, {fx['pages']} page(s)")
            return 0
        fixture = json.loads(FIXTURE.read_text(encoding="utf-8"))
        if fixture.get("done_sha256") != sha256_lf(DONE):
            raise BenchmarkError("done.md changed after the fetch")
        res = evaluate(fixture)
        if args.write:
            RESULTS.write_text(json.dumps(res, indent=1) + "\n", encoding="utf-8", newline="\n")
            print(f"WROTE {RESULTS.name}")
        else:
            saved = json.loads(RESULTS.read_text(encoding="utf-8"))
            if saved != res:
                raise BenchmarkError(f"{RESULTS.name} does not match a fresh evaluation")
        summary = {k: res[k] for k in ("outcome",) if k in res}
        print(f"PASS evaluate: industry {res['industry']['with_results']}/{res['industry']['n']}, "
              f"other {res['other']['with_results']}/{res['other']['n']}, "
              f"fisher={res.get('fisher_one_sided_float')}, newcombe={res.get('newcombe_wilson_95')}, {summary}")
        return 0
    except BenchmarkError as exc:
        print(f"FAIL {exc}")
        return 1


if __name__ == "__main__":
    sys.exit(main())
