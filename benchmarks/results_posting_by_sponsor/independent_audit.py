#!/usr/bin/env python3
"""Second method for PRED-0019. Imports nothing from results_posting_by_sponsor.py.

Re-reads the frozen fixture, re-applies the seven membership rules written as a table of
predicates, rebuilds the 2x2 table, computes the one-sided Fisher p by a ratio recurrence on the
hypergeometric pmf (exact fractions), and the Newcombe-Wilson bounds with decimal at 50 digits.
Compares with results_2026-11-29.json: counts and Fisher fraction exactly, bounds within 1e-9.

  --check   exit 0 only when every value agrees
"""
from __future__ import annotations

import argparse
import hashlib
import json
import sys
from decimal import Decimal, getcontext
from fractions import Fraction
from pathlib import Path

HERE = Path(__file__).resolve().parent
getcontext().prec = 50
Z = Decimal("1.959963984540054")
ALLOWED_PHASES = [["PHASE2"], ["PHASE3"], ["PHASE2", "PHASE3"], ["PHASE4"]]


def lf_sha(p: Path) -> str:
    return hashlib.sha256(p.read_bytes().replace(b"\r\n", b"\n")).hexdigest()


def in_window(text) -> bool:
    if not isinstance(text, str) or not text:
        return False
    padded = text if len(text) == 10 else text + "-01"
    return "2017-01-18" <= padded <= "2024-06-30"   # ISO strings compare in date order


RULES = [
    lambda s: s.get("studyType") == "INTERVENTIONAL",
    lambda s: any("cystic fibrosis" in str(c).casefold() for c in (s.get("conditions") or [])),
    lambda s: sorted(set(s.get("phases") or [])) in ALLOWED_PHASES,
    lambda s: s.get("overallStatus") in ("COMPLETED", "TERMINATED"),
    lambda s: in_window(s.get("primaryCompletionDate")),
    lambda s: "United States" in (s.get("countries") or []),
    lambda s: s.get("isFdaRegulatedDrug") is True,
]


def fisher_upper(a: int, n1: int, c: int, n2: int) -> Fraction:
    """P(X >= a), X hypergeometric with N = n1+n2, K = a+c successes, n1 draws; pmf by ratio recurrence."""
    big_n, k = n1 + n2, a + c
    lo = max(0, n1 - (big_n - k))
    hi = min(n1, k)
    pmf = {lo: Fraction(1)}
    for x in range(lo, hi):
        pmf[x + 1] = pmf[x] * Fraction((k - x) * (n1 - x), (x + 1) * (big_n - k - n1 + x + 1))
    total = sum(pmf.values())
    return sum(v for x, v in pmf.items() if x >= a) / total


def wilson_dec(k: int, n: int) -> tuple[Decimal, Decimal]:
    kd, nd = Decimal(k), Decimal(n)
    p = kd / nd
    z2 = Z * Z
    centre = (p + z2 / (2 * nd)) / (1 + z2 / nd)
    half = (Z / (1 + z2 / nd)) * (p * (1 - p) / nd + z2 / (4 * nd * nd)).sqrt()
    return centre - half, centre + half


def newcombe_dec(a: int, n1: int, c: int, n2: int) -> tuple[Decimal, Decimal]:
    l1, u1 = wilson_dec(a, n1)
    l2, u2 = wilson_dec(c, n2)
    p1, p2 = Decimal(a) / Decimal(n1), Decimal(c) / Decimal(n2)
    d = p1 - p2
    return d - ((p1 - l1) ** 2 + (u2 - p2) ** 2).sqrt(), d + ((u1 - p1) ** 2 + (p2 - l2) ** 2).sqrt()


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--check", action="store_true", required=True)
    ap.parse_args()
    fixture_path = HERE / "results_posting_fixture_2026-11-29.json"
    results = json.loads((HERE / "results_2026-11-29.json").read_text(encoding="utf-8"))
    raw = json.loads(fixture_path.read_text(encoding="utf-8"))
    errors = []

    if results["done_sha256"] != lf_sha(HERE / "done.md") or raw["done_sha256"] != results["done_sha256"]:
        errors.append("done.md hash mismatch")
    if results["fixture_sha256"] != lf_sha(fixture_path):
        errors.append("fixture hash mismatch")
    for s in raw["studies"]:
        bad = [k for k in s if k not in {"nctId", "studyType", "conditions", "phases", "overallStatus",
                                         "primaryCompletionDate", "leadSponsorClass", "isFdaRegulatedDrug",
                                         "hasResults", "countries"}]
        if bad:
            errors.append(f"{s.get('nctId')}: unexpected keys {bad}")

    kept = [s for s in raw["studies"] if all(rule(s) for rule in RULES)]
    ind = [s for s in kept if s.get("leadSponsorClass") == "INDUSTRY"]
    oth = [s for s in kept if s.get("leadSponsorClass") != "INDUSTRY"]
    a = sum(s.get("hasResults") is True for s in ind)
    c = sum(s.get("hasResults") is True for s in oth)
    n1, n2 = len(ind), len(oth)

    want = (results["industry"]["n"], results["industry"]["with_results"],
            results["other"]["n"], results["other"]["with_results"])
    if (n1, a, n2, c) != want:
        errors.append(f"2x2 table {(n1, a, n2, c)} != saved {want}")
    if sorted(s["nctId"] for s in ind) != results["industry"]["ncts"]:
        errors.append("industry NCT list differs")
    if sorted(s["nctId"] for s in oth) != results["other"]["ncts"]:
        errors.append("other NCT list differs")

    fp = fisher_upper(a, n1, c, n2)
    if f"{fp.numerator}/{fp.denominator}" != results.get("fisher_one_sided"):
        errors.append(f"Fisher {fp} != saved {results.get('fisher_one_sided')}")
    lo, hi = newcombe_dec(a, n1, c, n2)
    s_lo, s_hi = (Decimal(str(v)) for v in results["newcombe_wilson_95"])
    if abs(lo - s_lo) > Decimal("1e-9") or abs(hi - s_hi) > Decimal("1e-9"):
        errors.append(f"Newcombe ({lo:.12f}, {hi:.12f}) != saved ({s_lo}, {s_hi})")

    supported = n1 >= 10 and n2 >= 10 and Fraction(a, n1) > Fraction(c, n2) and fp < Fraction(1, 20) and lo > 0
    outcome = "could not test: too few trials" if (n1 < 10 or n2 < 10) else ("supported" if supported else "refuted")
    if outcome != results.get("outcome"):
        errors.append(f"outcome {outcome} != saved {results.get('outcome')}")

    if errors:
        for e in errors:
            print(f"FAIL {e}")
        return 1
    print(f"PASS independent audit: industry {a}/{n1}, other {c}/{n2}, Fisher {fp.numerator}/{fp.denominator}, "
          f"Newcombe-Wilson ({lo:.9f}, {hi:.9f}), outcome {outcome}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
