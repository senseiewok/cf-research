#!/usr/bin/env python3
"""Zero-shared-import independent verifier for benchmarks/lnp_heldout/results/results.json.

Re-computes SHA-256, unique DOI counts, lung/inhaled route isolation, physical-input completeness
(size, zeta, both), pKa mentions, per-study numeric-token counts, and free-text cell/shingle redaction
independently without importing lnp_heldout_audit.py.
"""
from __future__ import annotations

import collections
import csv
import hashlib
import json
import re
import sys
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parent.parent.parent
CSV_PATH = REPO_ROOT / "sources/downloads/lnp-atlas-2025/LNP_Atlas_DB_202509_v1.csv"
RESULTS_JSON = Path(__file__).resolve().parent / "results/results.json"
RESULTS_MD = Path(__file__).resolve().parent / "results/RESULTS.md"

EXPECTED_SHA256 = "624ba8424cc89855251ff20d8a3edf81f36e87a89b0f8c789c375860bbe83cb0"
LUNG_RE = re.compile(r"lung|pulmonary|airway|nebuliz|inhal|intratracheal|bronch|respiratory", re.I)
INH_RE = re.compile(r"\b(nebuliz\w*|inhal\w*|intratracheal|aerosol\w*|intranasal)\b", re.I)
SYS_RE = re.compile(r"\b(intravenous|i\.v\.|iv|intramuscular|subcutaneous)\b", re.I)
PKA_RE = re.compile(r"\bpka\b", re.I)
NUM_RE = re.compile(r"^([+-]?\d+(?:\.\d+)?(?:[eE][+-]?\d+)?)")


def is_num(cell: str | None) -> bool:
    s = (cell or "").strip()
    return bool(s) and s.lower() not in ("na", "n/a", "none", "nan", "null", "-") and bool(NUM_RE.match(s))


def main() -> int:
    csv_path = CSV_PATH
    if len(sys.argv) >= 3 and sys.argv[1] == "--csv":
        csv_path = Path(sys.argv[2])
    if not RESULTS_JSON.is_file() or not RESULTS_MD.is_file():
        print("FAIL: results.json or RESULTS.md missing", file=sys.stderr)
        return 1
    res = json.loads(RESULTS_JSON.read_text(encoding="utf-8"))
    md_text = RESULTS_MD.read_text(encoding="utf-8")
    json_text = RESULTS_JSON.read_text(encoding="utf-8")

    if not csv_path.is_file():
        print("SKIP_CSV: local manual CSV not present in this checkout; checking committed result invariants only.")
        assert res["outcome"] == "could_not_test", f"Expected could_not_test, got {res['outcome']}"
        assert res["source_sha256"] == EXPECTED_SHA256
        assert res["study_identity_diagnostic"]["negative_control_passed"] is True
        print("PASS (committed result invariants verified)")
        return 0

    raw = csv_path.read_bytes()
    sha = hashlib.sha256(raw).hexdigest()
    assert sha == EXPECTED_SHA256 == res["source_sha256"], "SHA-256 mismatch"

    rows = list(csv.DictReader(raw.decode("cp1252", errors="replace").splitlines()))
    assert len(rows) == res["dataset_totals"]["total_rows"], "Total rows mismatch"
    all_dois = {(r.get("paper_doi") or "").strip() for r in rows if (r.get("paper_doi") or "").strip()}
    assert len(all_dois) == res["dataset_totals"]["unique_paper_dois"], "Unique DOI count mismatch"

    # Independent free-text cell + 6-word shingle leak check across both JSON and Markdown
    out_words = re.findall(r"[A-Za-z0-9]+", (json_text + " " + md_text).lower())
    out_shingles = {" ".join(out_words[i : i + 6]) for i in range(max(0, len(out_words) - 5))}
    for col in ("synthesis_info", "bioactivity_profile", "nucleic_acid_sequence"):
        seen = set()
        for r in rows:
            t = (r.get(col) or "").strip()
            if not t or t in seen:
                continue
            seen.add(t)
            if len(t) >= 24:
                assert t not in json_text, f"Free-text leak in results.json from {col}"
                assert t not in md_text, f"Free-text leak in RESULTS.md from {col}"
            ws = re.findall(r"[A-Za-z0-9]+", t.lower())
            if len(ws) >= 6:
                for i in range(len(ws) - 5):
                    assert " ".join(ws[i : i + 6]) not in out_shingles, f"6-word shingle leak from {col}"

    # Independent per-study lung counts (route, size, zeta, both, pKa)
    by_lung_doi: dict[str, list[dict[str, str]]] = collections.defaultdict(list)
    lung_pka = 0
    for r in rows:
        blob = (r.get("paper_title") or "") + " " + (r.get("bioactivity_profile") or "") + " " + (r.get("synthesis_info") or "")
        if LUNG_RE.search(blob):
            by_lung_doi[(r.get("paper_doi") or "").strip()].append(r)
            if PKA_RE.search((r.get("bioactivity_profile") or "") + " " + (r.get("synthesis_info") or "")):
                lung_pka += 1

    assert len(by_lung_doi) == res["dataset_totals"]["lung_mention_dois"], "Lung DOI count mismatch"
    assert sum(len(v) for v in by_lung_doi.values()) == res["dataset_totals"]["lung_mention_rows"], "Lung row count mismatch"
    assert lung_pka == res["dataset_totals"]["pka_mentions_lung_rows"], "Lung pKa count mismatch"

    committed_by_doi = {s["paper_doi"]: s for s in res["lung_study_feasibility_table"]}
    inh_dois = 0
    inh_both_ge5 = 0
    for doi, rs in by_lung_doi.items():
        s = committed_by_doi[doi]
        n_sz = sum(is_num(r.get("particle_size_nm_std")) for r in rs)
        n_zt = sum(is_num(r.get("zeta_potential_mv_std")) for r in rs)
        n_bo = sum(is_num(r.get("particle_size_nm_std")) and is_num(r.get("zeta_potential_mv_std")) for r in rs)
        assert n_sz == s["n_with_size_nm"], f"Size mismatch on {doi}"
        assert n_zt == s["n_with_zeta_mv"], f"Zeta mismatch on {doi}"
        assert n_bo == s["n_with_both_size_and_zeta"], f"Size+Zeta mismatch on {doi}"
        rblob = " ".join((r.get("bioactivity_profile") or "") + " " + (r.get("synthesis_info") or "") for r in rs)
        is_inh = bool(INH_RE.search(rblob)) and not bool(SYS_RE.search(rblob))
        assert is_inh == (s["route_class"] == "inhaled_airway"), f"Route mismatch on {doi}"
        if is_inh:
            inh_dois += 1
            if n_bo >= 5:
                inh_both_ge5 += 1

    assert inh_dois == res["dataset_totals"]["inhaled_airway_dois"], "Inhaled DOI count mismatch"
    assert inh_both_ge5 == res["pre_registered_gates"]["inhaled_studies_with_size_and_zeta"], "Inhaled size+zeta gate mismatch"
    assert res["pre_registered_gates"]["inhaled_studies_fully_qualifying"] == 0
    assert res["outcome"] == "could_not_test"
    fp_r = res["study_identity_diagnostic"]["real_labels"]
    fp_s = res["study_identity_diagnostic"]["shuffled_label_negative_control"]
    assert fp_r["n_rows"] == fp_s["n_rows"] and fp_r["accuracy"] > 0.80 and fp_s["accuracy"] <= 0.15
    assert res["study_identity_diagnostic"]["negative_control_passed"] is True
    print(
        f"PASS: independent_audit verified {len(rows)} rows, {len(all_dois)} DOIs, "
        f"{len(by_lung_doi)} lung DOIs ({inh_dois} inhaled, {inh_both_ge5} with size+zeta>=5), "
        f"0 free-text/shingle leaks, outcome=could_not_test"
    )
    return 0


if __name__ == "__main__":
    sys.exit(main())
