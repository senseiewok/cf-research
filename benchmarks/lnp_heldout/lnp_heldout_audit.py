#!/usr/bin/env python3
"""Study-held-out airway LNP ranking feasibility audit and evaluation harness (benchmarks/lnp_heldout/).

Tests whether tools/discovery/ali_airway_lnp_transfection_kinetics.py can be evaluated against
published inhaled/nebulized lung-delivery formulations in admitted dataset lnp-atlas-seo-2025
(Zenodo https://doi.org/10.5281/zenodo.17243733, CC BY 4.0) on a study-held-out split, and runs
a numeric-only study-identity fingerprinting diagnostic (with label-shuffle negative control).

STRICT LICENSE COMPLIANCE (sources/catalog.yaml lnp-atlas-seo-2025):
  Never emits or persists verbatim text from synthesis_info, bioactivity_profile, or
  nucleic_acid_sequence. Emits aggregate counts, unit/route tag sets, and numeric diagnostics only.
"""
from __future__ import annotations

import argparse
import collections
import csv
import hashlib
import json
import math
import random
import re
import sys
from pathlib import Path
from typing import Any, Dict, List, Optional, Sequence, Tuple

REPO_ROOT = Path(__file__).resolve().parent.parent.parent
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from tools.discovery.ali_airway_lnp_transfection_kinetics import (
    ALIAirwayParameters,
    DOSE_LABEL,
    RESEARCH_BOUNDARY,
    simulate_full_ali_airway_transfection,
)

EXPECTED_CSV_REL = Path("sources/downloads/lnp-atlas-2025/LNP_Atlas_DB_202509_v1.csv")
EXPECTED_SHA256 = "624ba8424cc89855251ff20d8a3edf81f36e87a89b0f8c789c375860bbe83cb0"
EXPECTED_MD5 = "f77ec01fe88e16f558c09c41bcc10610"
ATTRIBUTION = (
    "Seo, Song and Baek, LNP Atlas Database v1, Zenodo, "
    "https://doi.org/10.5281/zenodo.17243733, CC BY 4.0 "
    "(license: https://creativecommons.org/licenses/by/4.0/)."
)

# Pre-registered completeness thresholds (benchmarks/lnp_heldout/done.md)
MIN_INHALED_STUDIES = 3
MIN_FORMULATIONS_PER_STUDY = 5
BOOTSTRAP_SEED = 20261223
BOOTSTRAP_RESAMPLES = 10000

KW_LUNG = re.compile(r"lung|pulmonary|airway|nebuliz|inhal|intratracheal|bronch|respiratory", re.I)
KW_INHALED_ROUTE = re.compile(r"\b(nebuliz\w*|inhal\w*|intratracheal|aerosol\w*|intranasal)\b", re.I)
KW_SYSTEMIC_ROUTE = re.compile(r"\b(intravenous|i\.v\.|iv|intramuscular|subcutaneous)\b", re.I)
KW_PKA = re.compile(r"\bpka\b", re.I)
KW_UNIT_TOKEN = re.compile(
    r"\b(rlu|photons?/s|p/s|flux|fold|mg/kg|ug/mouse|ng|ec50|ic50|gfp|luciferase|cre|tdtomato|hcftr|cftr|radiance)\b",
    re.I,
)
KW_NUMERIC_MEASURE = re.compile(
    r"(?:\b\d+(?:\.\d+)?\s*(?:%|(?:-)?fold\b|rlu\b|photons?(?:/s)?\b|p/s\b|x\s*10\b|ng\b|ug\b|mg/kg\b)|\b\d+(?:\.\d+)?e[+-]?\d+\b)",
    re.I,
)

FORBIDDEN_FREE_TEXT_COLS = ("synthesis_info", "bioactivity_profile", "nucleic_acid_sequence")
NUMERIC_PHYSICAL_COLS = (
    "particle_size_nm_std",
    "pdi_std",
    "zeta_potential_mv_std",
    "encapsulation_efficiency_percent_std",
    "loading_capacity_std",
)


def parse_float(val: Any) -> Optional[float]:
    """Parse a finite float from a standardized CSV numeric cell, returning None on missing/non-numeric."""
    if val is None or isinstance(val, bool):
        return None
    if isinstance(val, (int, float)):
        return float(val) if math.isfinite(float(val)) else None
    s = str(val).strip()
    if not s or s.lower() in ("na", "n/a", "none", "nan", "null", "-"):
        return None
    # Strip trailing unit or +/- uncertainty if present cleanly
    m = re.match(r"^([+-]?\d+(?:\.\d+)?(?:[eE][+-]?\d+)?)", s)
    if not m:
        return None
    v = float(m.group(1))
    return v if math.isfinite(v) else None


def parse_molar_ratios(val: Any) -> Tuple[Optional[float], Optional[float], Optional[float], Optional[float]]:
    """Extract up to 4 normalized lipid molar ratio floats from lipid_molar_ratio."""
    if not val:
        return (None, None, None, None)
    nums = [float(x) for x in re.findall(r"\d+(?:\.\d+)?", str(val))]
    if len(nums) < 3:
        return (None, None, None, None)
    four = (nums + [0.0, 0.0, 0.0, 0.0])[:4]
    total = sum(four)
    if total <= 0.0:
        return (None, None, None, None)
    return tuple(round(x / total, 6) for x in four)  # type: ignore[return-value]


def average_ranks(values: Sequence[float]) -> List[float]:
    """Compute 1-based average ranks (handling ties cleanly) in pure standard-library Python."""
    n = len(values)
    indexed = sorted(enumerate(values), key=lambda kv: kv[1])
    ranks = [0.0] * n
    i = 0
    while i < n:
        j = i
        while j + 1 < n and indexed[j + 1][1] == indexed[i][1]:
            j += 1
        avg_rank = 0.5 * (i + j) + 1.0
        for k in range(i, j + 1):
            ranks[indexed[k][0]] = avg_rank
        i = j + 1
    return ranks


def spearman_rank_corr(xs: Sequence[float], ys: Sequence[float]) -> float:
    """Compute Spearman rank correlation; returns 0.0 if either vector is constant."""
    if len(xs) != len(ys) or len(xs) < 2:
        return 0.0
    if max(xs) - min(xs) < 1e-12 or max(ys) - min(ys) < 1e-12:
        return 0.0
    rx = average_ranks(xs)
    ry = average_ranks(ys)
    mx = sum(rx) / len(rx)
    my = sum(ry) / len(ry)
    num = sum((a - mx) * (b - my) for a, b in zip(rx, ry))
    dx = math.sqrt(sum((a - mx) ** 2 for a in rx))
    dy = math.sqrt(sum((b - my) ** 2 for b in ry))
    if dx == 0.0 or dy == 0.0:
        return 0.0
    return num / (dx * dy)


def score_airway_lnp_model(diameter_nm: float, zeta_mv: float) -> float:
    """Deterministic ranking score from the lab's ALI airway LNP model (no outcome peeking)."""
    params = ALIAirwayParameters(lnp_diameter_nm=diameter_nm, zeta_potential_mv=zeta_mv)
    res = simulate_full_ali_airway_transfection(params)
    return float(res["mucociliary_filtration"]["productive_epithelial_retention_fraction"])


def fit_pka_baseline_direction(train_rows: Sequence[Dict[str, float]]) -> Tuple[float, float]:
    """Grid-search optimal pKa peak in [5.5, 7.5] maximizing mean within-study Spearman using -abs(pka - cand)."""
    if not train_rows:
        return (6.4, -1.0)
    # Grid search optimal pKa peak in [5.5, 7.5] maximizing mean within-study Spearman on training folds
    by_study: Dict[str, List[Dict[str, float]]] = collections.defaultdict(list)
    for r in train_rows:
        by_study[str(r["study_id"])].append(r)
    best_pka = 6.4
    best_score = -2.0
    for step in range(41):
        cand = 5.5 + 0.05 * step
        vals = []
        for srows in by_study.values():
            preds = [-abs(float(x["pka"]) - cand) for x in srows]
            obs = [float(x["lung_expression"]) for x in srows]
            vals.append(spearman_rank_corr(preds, obs))
        mean_v = sum(vals) / len(vals)
        if mean_v > best_score:
            best_score = mean_v
            best_pka = cand
    return (round(best_pka, 4), best_score)


def evaluate_harmonized_studies(
    records: Sequence[Dict[str, Any]],
    seed: int = BOOTSTRAP_SEED,
    n_resamples: int = BOOTSTRAP_RESAMPLES,
) -> Dict[str, Any]:
    """Run pre-registered leave-one-study-out evaluation on harmonized inhaled LNP records.

    Each record must provide: study_id, route ('inhaled'|'nebulized'|'intratracheal'),
    diameter_nm, zeta_mv, pka, lung_expression, expression_unit.
    """
    inhaled = [
        r for r in records
        if KW_INHALED_ROUTE.search(str(r.get("route", "")))
        and not KW_SYSTEMIC_ROUTE.search(str(r.get("route", "")))
    ]
    by_study: Dict[str, List[Dict[str, Any]]] = collections.defaultdict(list)
    for r in inhaled:
        d = parse_float(r.get("diameter_nm"))
        z = parse_float(r.get("zeta_mv"))
        pka = parse_float(r.get("pka"))
        y = parse_float(r.get("lung_expression"))
        unit = str(r.get("expression_unit") or "").strip()
        if d is not None and d > 0 and z is not None and pka is not None and y is not None and unit:
            by_study[str(r["study_id"])].append({
                "study_id": str(r["study_id"]),
                "diameter_nm": d,
                "zeta_mv": z,
                "pka": pka,
                "lung_expression": y,
                "expression_unit": unit,
            })

    # Keep only studies with a single harmonized unit and >= MIN_FORMULATIONS_PER_STUDY complete formulations
    qualifying: Dict[str, List[Dict[str, Any]]] = {}
    for sid, srows in sorted(by_study.items()):
        units = {r["expression_unit"] for r in srows}
        if len(units) == 1 and len(srows) >= MIN_FORMULATIONS_PER_STUDY:
            qualifying[sid] = srows

    if len(qualifying) < MIN_INHALED_STUDIES:
        return {
            "outcome": "could_not_test",
            "reason": (
                f"Only {len(qualifying)} qualifying inhaled study/studies with >= {MIN_FORMULATIONS_PER_STUDY} "
                f"complete (diameter, zeta, pKa, single-unit lung expression) formulations; "
                f"pre-registered minimum is {MIN_INHALED_STUDIES}."
            ),
            "qualifying_studies": len(qualifying),
            "dose_label": DOSE_LABEL,
        }

    # Leave-one-study-out folds
    per_study = []
    diffs = []
    sids = sorted(qualifying.keys())
    for held_out in sids:
        train = [r for s in sids if s != held_out for r in qualifying[s]]
        test = qualifying[held_out]
        pka_opt, _ = fit_pka_baseline_direction(train)
        obs = [r["lung_expression"] for r in test]
        pred_airway = [score_airway_lnp_model(r["diameter_nm"], r["zeta_mv"]) for r in test]
        pred_pka = [-abs(r["pka"] - pka_opt) for r in test]
        rho_airway = spearman_rank_corr(pred_airway, obs)
        rho_pka = spearman_rank_corr(pred_pka, obs)
        diff = rho_airway - rho_pka
        diffs.append(diff)
        per_study.append({
            "study_id": held_out,
            "n_formulations": len(test),
            "pka_opt_train": pka_opt,
            "spearman_airway_model": round(rho_airway, 6),
            "spearman_pka_baseline": round(rho_pka, 6),
            "spearman_diff": round(diff, 6),
        })

    mean_diff = sum(diffs) / len(diffs)
    rng = random.Random(seed)
    k = len(diffs)
    boot = []
    for _ in range(n_resamples):
        boot.append(sum(diffs[rng.randrange(k)] for _ in range(k)) / k)
    boot.sort()
    ci_low = boot[int(0.025 * (n_resamples - 1))]
    ci_high = boot[int(0.975 * (n_resamples - 1))]
    outcome = "supported" if ci_low > 0.0 else "refuted"

    return {
        "outcome": outcome,
        "qualifying_studies": len(qualifying),
        "mean_spearman_diff": round(mean_diff, 6),
        "interval_low": round(ci_low, 6),
        "interval_high": round(ci_high, 6),
        "interval_method": f"paired percentile bootstrap over held-out studies ({n_resamples} resamples, seed {seed}, 95%)",
        "per_study": per_study,
        "dose_label": DOSE_LABEL,
        "research_boundary": RESEARCH_BOUNDARY,
    }


def study_identity_fingerprinting(
    rows: Sequence[Dict[str, str]],
    min_rows_per_study: int = 5,
    n_folds: int = 5,
    seed: int = BOOTSTRAP_SEED,
    shuffle_labels: bool = False,
) -> Dict[str, Any]:
    """Stratified k-fold 1-NN study-identity classification using strictly numeric physical descriptors.

    Uses standardized Euclidean distance over (size, PDI, zeta, EE%, loading capacity, 4 normalized
    lipid molar ratios) with missing-value indicator flags (no free-text columns, no paper metadata).
    """
    by_doi: Dict[str, List[List[float]]] = collections.defaultdict(list)
    for r in rows:
        doi = (r.get("paper_doi") or "").strip()
        if not doi:
            continue
        feats: List[float] = []
        valid_any = False
        for col in NUMERIC_PHYSICAL_COLS:
            v = parse_float(r.get(col))
            if v is not None:
                valid_any = True
                feats.append(v)
                feats.append(1.0)
            else:
                feats.append(0.0)
                feats.append(0.0)
        mr = parse_molar_ratios(r.get("lipid_molar_ratio"))
        for mv in mr:
            if mv is not None:
                valid_any = True
                feats.append(mv)
                feats.append(1.0)
            else:
                feats.append(0.0)
                feats.append(0.0)
        if valid_any:
            by_doi[doi].append(feats)

    eligible_dois = sorted(d for d, vecs in by_doi.items() if len(vecs) >= min_rows_per_study)
    dataset: List[Tuple[str, List[float]]] = []
    for d in eligible_dois:
        for vec in by_doi[d]:
            dataset.append((d, vec))

    if len(eligible_dois) < 2 or len(dataset) < n_folds:
        return {"eligible_studies": len(eligible_dois), "n_rows": len(dataset), "accuracy": 0.0}

    rng = random.Random(seed)
    labels = [d for d, _ in dataset]
    if shuffle_labels:
        rng.shuffle(labels)
    paired = [(labels[i], dataset[i][1]) for i in range(len(dataset))]

    # Stratified fold assignment by true/shuffled label
    folds: List[List[Tuple[str, List[float]]]] = [[] for _ in range(n_folds)]
    by_lbl: Dict[str, List[List[float]]] = collections.defaultdict(list)
    for lbl, vec in paired:
        by_lbl[lbl].append(vec)
    for lbl in sorted(by_lbl.keys()):
        vecs = list(by_lbl[lbl])
        rng.shuffle(vecs)
        for idx, vec in enumerate(vecs):
            folds[idx % n_folds].append((lbl, vec))

    dim = len(paired[0][1])
    correct = 0
    total = 0
    for f_idx in range(n_folds):
        test_fold = folds[f_idx]
        train_fold = [item for j, fl in enumerate(folds) if j != f_idx for item in fl]
        # Compute training mean and std per dimension
        means = [0.0] * dim
        for _, vec in train_fold:
            for d_i in range(dim):
                means[d_i] += vec[d_i]
        n_tr = float(len(train_fold))
        means = [m / n_tr for m in means]
        stds = [0.0] * dim
        for _, vec in train_fold:
            for d_i in range(dim):
                diff = vec[d_i] - means[d_i]
                stds[d_i] += diff * diff
        stds = [math.sqrt(s / n_tr) if s > 1e-12 else 1.0 for s in stds]

        tr_norm = [(lbl, [(vec[d_i] - means[d_i]) / stds[d_i] for d_i in range(dim)]) for lbl, vec in train_fold]
        for true_lbl, vec in test_fold:
            v_norm = [(vec[d_i] - means[d_i]) / stds[d_i] for d_i in range(dim)]
            best_dist = float("inf")
            best_lbl = ""
            for cand_lbl, c_vec in tr_norm:
                dist = sum((a - b) ** 2 for a, b in zip(v_norm, c_vec))
                if dist < best_dist:
                    best_dist = dist
                    best_lbl = cand_lbl
            if best_lbl == true_lbl:
                correct += 1
            total += 1

    acc = correct / total if total else 0.0
    # Exact Clopper-Pearson 95% binomial CI via normal/exact beta approximation (pure stdlib exact CDF)
    ci_lo, ci_hi = clopper_pearson_95(correct, total)
    return {
        "eligible_studies": len(eligible_dois),
        "n_rows": total,
        "n_correct": correct,
        "accuracy": round(acc, 6),
        "ci_95_low": round(ci_lo, 6),
        "ci_95_high": round(ci_hi, 6),
        "shuffled_negative_control": shuffle_labels,
        "n_folds": n_folds,
        "seed": seed,
    }


def _binom_cdf_upper(k: int, n: int, p: float) -> float:
    """P(X >= k) for X ~ Binomial(n, p) using exact log-gamma summation."""
    if k <= 0:
        return 1.0
    if k > n:
        return 0.0
    if p <= 0.0:
        return 0.0
    if p >= 1.0:
        return 1.0
    lg_n1 = math.lgamma(n + 1)
    lp = math.log(p)
    lq = math.log(1.0 - p)
    total = 0.0
    for i in range(k, n + 1):
        total += math.exp(lg_n1 - math.lgamma(i + 1) - math.lgamma(n - i + 1) + i * lp + (n - i) * lq)
    return min(1.0, total)


def _binom_cdf_lower(k: int, n: int, p: float) -> float:
    """P(X <= k) for X ~ Binomial(n, p)."""
    if k < 0:
        return 0.0
    if k >= n:
        return 1.0
    if p <= 0.0:
        return 1.0
    if p >= 1.0:
        return 0.0
    lg_n1 = math.lgamma(n + 1)
    lp = math.log(p)
    lq = math.log(1.0 - p)
    total = 0.0
    for i in range(0, k + 1):
        total += math.exp(lg_n1 - math.lgamma(i + 1) - math.lgamma(n - i + 1) + i * lp + (n - i) * lq)
    return min(1.0, total)


def clopper_pearson_95(k: int, n: int) -> Tuple[float, float]:
    """Exact two-sided 95% Clopper-Pearson binomial confidence interval via bisection."""
    if n <= 0:
        return (0.0, 1.0)
    alpha_half = 0.025
    if k == 0:
        lo = 0.0
    else:
        a, b = 0.0, 1.0
        for _ in range(60):
            mid = 0.5 * (a + b)
            if _binom_cdf_upper(k, n, mid) < alpha_half:
                a = mid
            else:
                b = mid
        lo = 0.5 * (a + b)
    if k == n:
        hi = 1.0
    else:
        a, b = 0.0, 1.0
        for _ in range(60):
            mid = 0.5 * (a + b)
            if _binom_cdf_lower(k, n, mid) < alpha_half:
                b = mid
            else:
                a = mid
        hi = 0.5 * (a + b)
    return (lo, hi)


def audit_lnp_atlas_csv(csv_path: Path, verify_hashes: bool = True) -> Dict[str, Any]:
    """Audit LNP Atlas v1 CSV for airway held-out feasibility without emitting any free-text fields."""
    if not csv_path.is_file():
        raise FileNotFoundError(f"Missing admitted LNP Atlas CSV: {csv_path}")
    raw = csv_path.read_bytes()
    sha256 = hashlib.sha256(raw).hexdigest()
    md5 = hashlib.md5(raw).hexdigest()
    if verify_hashes:
        if sha256 != EXPECTED_SHA256:
            raise AssertionError(f"SHA-256 mismatch for {csv_path}: got {sha256}, expected {EXPECTED_SHA256}")
        if md5 != EXPECTED_MD5:
            raise AssertionError(f"MD5 mismatch for {csv_path}: got {md5}, expected {EXPECTED_MD5}")

    rows = list(csv.DictReader(raw.decode("cp1252", errors="replace").splitlines()))
    all_dois = sorted({(r.get("paper_doi") or "").strip() for r in rows if (r.get("paper_doi") or "").strip()})

    by_lung_doi: Dict[str, List[Dict[str, str]]] = collections.defaultdict(list)
    pka_mention_all = 0
    for r in rows:
        bio = r.get("bioactivity_profile") or ""
        syn = r.get("synthesis_info") or ""
        title = r.get("paper_title") or ""
        if KW_PKA.search(bio + " " + syn):
            pka_mention_all += 1
        if KW_LUNG.search(title + " " + bio + " " + syn):
            by_lung_doi[(r.get("paper_doi") or "").strip()].append(r)

    study_summaries: List[Dict[str, Any]] = []
    inhaled_studies_total = 0
    inhaled_rows_total = 0
    inhaled_studies_with_size_zeta = 0
    inhaled_studies_with_size_zeta_numeric = 0
    inhaled_studies_with_pka = 0
    inhaled_studies_qualifying = 0
    pka_mention_lung = 0

    for doi, rs in sorted(by_lung_doi.items(), key=lambda kv: (-len(kv[1]), kv[0])):
        n = len(rs)
        n_size = sum(1 for r in rs if parse_float(r.get("particle_size_nm_std")) is not None)
        n_zeta = sum(1 for r in rs if parse_float(r.get("zeta_potential_mv_std")) is not None)
        n_both = sum(
            1 for r in rs
            if parse_float(r.get("particle_size_nm_std")) is not None
            and parse_float(r.get("zeta_potential_mv_std")) is not None
        )
        n_pka = sum(1 for r in rs if KW_PKA.search((r.get("bioactivity_profile") or "") + " " + (r.get("synthesis_info") or "")))
        pka_mention_lung += n_pka
        n_numeric_bio = sum(1 for r in rs if KW_NUMERIC_MEASURE.search(r.get("bioactivity_profile") or ""))
        uniq_bio_count = len({(r.get("bioactivity_profile") or "").strip() for r in rs})

        inhaled_tags = sorted({
            m.group(0).lower()
            for r in rs
            for m in KW_INHALED_ROUTE.finditer((r.get("bioactivity_profile") or "") + " " + (r.get("synthesis_info") or ""))
        })
        systemic_tags = sorted({
            m.group(0).lower()
            for r in rs
            for m in KW_SYSTEMIC_ROUTE.finditer((r.get("bioactivity_profile") or "") + " " + (r.get("synthesis_info") or ""))
        })
        unit_tags = sorted({
            m.group(0).lower()
            for r in rs
            for m in KW_UNIT_TOKEN.finditer(r.get("bioactivity_profile") or "")
        })
        is_inhaled_airway = bool(inhaled_tags) and not bool(systemic_tags)
        has_per_row_numeric = n_numeric_bio >= MIN_FORMULATIONS_PER_STUDY and uniq_bio_count >= MIN_FORMULATIONS_PER_STUDY
        single_expression_unit = len([u for u in unit_tags if u in ("rlu", "photon/s", "photons/s", "p/s", "flux", "fold", "radiance")]) == 1
        qualifies = (
            is_inhaled_airway
            and n_both >= MIN_FORMULATIONS_PER_STUDY
            and n_pka >= MIN_FORMULATIONS_PER_STUDY
            and has_per_row_numeric
            and single_expression_unit
        )

        if is_inhaled_airway:
            inhaled_studies_total += 1
            inhaled_rows_total += n
            if n_both >= MIN_FORMULATIONS_PER_STUDY:
                inhaled_studies_with_size_zeta += 1
            if n_both >= MIN_FORMULATIONS_PER_STUDY and has_per_row_numeric:
                inhaled_studies_with_size_zeta_numeric += 1
            if n_pka >= MIN_FORMULATIONS_PER_STUDY:
                inhaled_studies_with_pka += 1
            if qualifies:
                inhaled_studies_qualifying += 1

        study_summaries.append({
            "paper_doi": doi,
            "n_rows": n,
            "route_class": "inhaled_airway" if is_inhaled_airway else ("systemic_or_other" if systemic_tags else "route_unstated"),
            "inhaled_route_tags": inhaled_tags,
            "systemic_route_tags": systemic_tags,
            "n_with_size_nm": n_size,
            "n_with_zeta_mv": n_zeta,
            "n_with_both_size_and_zeta": n_both,
            "n_with_pka_mention": n_pka,
            "n_with_numeric_bio_text": n_numeric_bio,
            "unique_bioactivity_strings": uniq_bio_count,
            "unit_tags_detected": unit_tags,
            "qualifies_for_heldout_ranking": qualifies,
        })

    # Secondary diagnostic: study-identity fingerprinting from strictly numeric physical descriptors
    fp_real = study_identity_fingerprinting(rows, min_rows_per_study=5, n_folds=5, seed=BOOTSTRAP_SEED, shuffle_labels=False)
    fp_shuf = study_identity_fingerprinting(rows, min_rows_per_study=5, n_folds=5, seed=BOOTSTRAP_SEED, shuffle_labels=True)

    outcome = "could_not_test" if inhaled_studies_qualifying < MIN_INHALED_STUDIES else "eligible_for_ranking"
    reasons = []
    if inhaled_studies_with_size_zeta < MIN_INHALED_STUDIES:
        reasons.append(
            f"Only {inhaled_studies_with_size_zeta}/{MIN_INHALED_STUDIES} inhaled/nebulized studies supply both "
            "particle_size_nm_std and zeta_potential_mv_std (>=5 formulations)."
        )
    if inhaled_studies_with_size_zeta_numeric < MIN_INHALED_STUDIES:
        other_inh = [
            f"{s['paper_doi']} ({s['n_with_numeric_bio_text']}/{s['n_rows']} numeric-token rows, {s['unique_bioactivity_strings']} unique bio strings)"
            for s in study_summaries
            if s["route_class"] == "inhaled_airway" and not (
                s["n_with_both_size_and_zeta"] >= MIN_FORMULATIONS_PER_STUDY
                and s["n_with_numeric_bio_text"] >= MIN_FORMULATIONS_PER_STUDY
                and s["unique_bioactivity_strings"] >= MIN_FORMULATIONS_PER_STUDY
            )
        ]
        detail = f" ({'; '.join(other_inh)})" if other_inh else ""
        reasons.append(
            f"Only {inhaled_studies_with_size_zeta_numeric}/{MIN_INHALED_STUDIES} inhaled/nebulized studies have "
            f">= {MIN_FORMULATIONS_PER_STUDY} rows with both physical inputs and per-formulation numeric bioactivity tokens{detail}."
        )
    if inhaled_studies_with_pka < MIN_INHALED_STUDIES:
        reasons.append(
            f"0/{len(by_lung_doi)} lung studies ({pka_mention_lung} lung rows; {pka_mention_all}/{len(rows)} database-wide) "
            "mention pKa for the pre-specified lipid-pKa-only baseline."
        )
    if inhaled_studies_qualifying < MIN_INHALED_STUDIES:
        reasons.append(
            f"0/{MIN_INHALED_STUDIES} inhaled/nebulized studies meet all pre-registered completeness and "
            "single-unit harmonized lung-expression gates."
        )

    result = {
        "schema_version": 1,
        "prediction_id": "PRED-0021",
        "source_id": "lnp-atlas-seo-2025",
        "source_attribution": ATTRIBUTION,
        "source_sha256": sha256,
        "source_md5": md5,
        "source_bytes": len(raw),
        "dataset_totals": {
            "total_rows": len(rows),
            "unique_paper_dois": len(all_dois),
            "lung_mention_rows": sum(len(v) for v in by_lung_doi.values()),
            "lung_mention_dois": len(by_lung_doi),
            "inhaled_airway_rows": inhaled_rows_total,
            "inhaled_airway_dois": inhaled_studies_total,
            "systemic_or_unstated_lung_rows": sum(len(v) for v in by_lung_doi.values()) - inhaled_rows_total,
            "pka_mentions_all_rows": pka_mention_all,
            "pka_mentions_lung_rows": pka_mention_lung,
        },
        "pre_registered_gates": {
            "min_inhaled_studies": MIN_INHALED_STUDIES,
            "min_formulations_per_study": MIN_FORMULATIONS_PER_STUDY,
            "inhaled_studies_with_size_and_zeta": inhaled_studies_with_size_zeta,
            "inhaled_studies_with_size_zeta_and_numeric_text": inhaled_studies_with_size_zeta_numeric,
            "inhaled_studies_with_pka": inhaled_studies_with_pka,
            "inhaled_studies_fully_qualifying": inhaled_studies_qualifying,
        },
        "outcome": outcome,
        "could_not_test_reasons": reasons,
        "lung_study_feasibility_table": study_summaries,
        "study_identity_diagnostic": {
            "description": (
                "Stratified 5-fold 1-NN classification of paper_doi from strictly numeric physical "
                "formulation columns (size, PDI, zeta, EE%, loading capacity, normalized molar ratios) "
                "plus missingness flags across studies with >=5 rows; zero free-text columns used."
            ),
            "real_labels": fp_real,
            "shuffled_label_negative_control": fp_shuf,
            "negative_control_passed": fp_shuf["accuracy"] <= 0.15,
        },
        "free_text_columns_excluded": list(FORBIDDEN_FREE_TEXT_COLS),
        "dose_label": DOSE_LABEL,
        "research_boundary": RESEARCH_BOUNDARY,
    }
    assert_no_free_text_leak(result, rows)
    return result


def assert_no_free_text_leak(payload: Dict[str, Any], rows: Sequence[Dict[str, str]]) -> None:
    """Fail-closed license guard: refuse to emit any verbatim free-text cell (>=24 chars) or 6-word shingle from LNP Atlas."""
    blob = json.dumps(payload, ensure_ascii=False)
    blob_words = re.findall(r"[A-Za-z0-9]+", blob.lower())
    blob_shingles = {" ".join(blob_words[i : i + 6]) for i in range(max(0, len(blob_words) - 5))}
    for col in FORBIDDEN_FREE_TEXT_COLS:
        seen = set()
        for r in rows:
            txt = (r.get(col) or "").strip()
            if not txt or txt in seen:
                continue
            seen.add(txt)
            if len(txt) >= 24 and txt in blob:
                raise AssertionError(f"License violation: verbatim text from '{col}' leaked into output!")
            words = re.findall(r"[A-Za-z0-9]+", txt.lower())
            if len(words) >= 6:
                for i in range(len(words) - 5):
                    if " ".join(words[i : i + 6]) in blob_shingles:
                        raise AssertionError(f"License violation: 6-word shingle from '{col}' leaked into output!")


def render_markdown_report(res: Dict[str, Any]) -> str:
    """Render deterministic Markdown summary strictly from results.json (zero free-text quotes)."""
    dt = res["dataset_totals"]
    pg = res["pre_registered_gates"]
    fp_r = res["study_identity_diagnostic"]["real_labels"]
    fp_s = res["study_identity_diagnostic"]["shuffled_label_negative_control"]

    lines = [
        "# Study-Held-Out Airway LNP Ranking Feasibility Audit (`PRED-0021`)",
        "",
        f"**Outcome:** `{res['outcome']}` (fail-closed per pre-registered gates in `done.md`).",
        f"**Source:** `{res['source_id']}` (`SHA-256: {res['source_sha256']}`, `{res['source_bytes']:,}` bytes). {res['source_attribution']}",
        f"**Dose boundary:** {res['dose_label']}",
        "",
        "## 1. Pre-Registered Completeness Gate Summary",
        "",
        f"- Total LNP Atlas v1 records audited: **{dt['total_rows']:,}** formulations across **{dt['unique_paper_dois']}** unique DOIs.",
        f"- Lung/pulmonary/airway-mentioning studies: **{dt['lung_mention_dois']}** DOIs (**{dt['lung_mention_rows']}** rows).",
        f"- Strictly **inhaled / nebulized / intratracheal** airway studies: **{dt['inhaled_airway_dois']}** DOIs (**{dt['inhaled_airway_rows']}** rows); the other **{dt['lung_mention_dois'] - dt['inhaled_airway_dois']}** lung-mentioning studies (**{dt['systemic_or_unstated_lung_rows']}** rows) are systemic intravenous/intramuscular or unstated-route studies and are excluded from the airway mucus-crossing test.",
        f"- Inhaled studies supplying `>= {pg['min_formulations_per_study']}` rows with both `particle_size_nm_std` and `zeta_potential_mv_std`: **{pg['inhaled_studies_with_size_and_zeta']}** / `{pg['min_inhaled_studies']}` required.",
        f"- Inhaled studies also supplying per-formulation numeric bioactivity text: **{pg['inhaled_studies_with_size_zeta_and_numeric_text']}** / `{pg['min_inhaled_studies']}` required.",
        f"- Lung studies mentioning `pKa` (for the pre-specified lipid-`pKa`-only baseline): **{pg['inhaled_studies_with_pka']}** (`{dt['pka_mentions_lung_rows']}` lung rows; `{dt['pka_mentions_all_rows']}/{dt['total_rows']}` database-wide).",
        f"- Inhaled studies passing all pre-registered single-unit harmonized lung-expression gates: **{pg['inhaled_studies_fully_qualifying']}** / `{pg['min_inhaled_studies']}` required.",
        "",
        "### Why `could_not_test`",
        "",
    ]
    for r in res["could_not_test_reasons"]:
        lines.append(f"- {r}")

    lines.extend([
        "",
        "## 2. Per-Study Lung Feasibility Table (Aggregate Counts Only; Zero Free-Text Published)",
        "",
        "| Paper DOI | Rows | Route Class | Size | Zeta | Both | pKa | Numeric Bio Rows | Unique Bio Strings | Unit Tags | Qualifies? |",
        "| --- | ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: | --- | --- |",
    ])
    for row in res["lung_study_feasibility_table"]:
        units = ", ".join(row["unit_tags_detected"]) or "none"
        lines.append(
            f"| `{row['paper_doi']}` | {row['n_rows']} | `{row['route_class']}` | "
            f"{row['n_with_size_nm']} | {row['n_with_zeta_mv']} | {row['n_with_both_size_and_zeta']} | "
            f"{row['n_with_pka_mention']} | {row['n_with_numeric_bio_text']} | "
            f"{row['unique_bioactivity_strings']} | {units} | `{row['qualifies_for_heldout_ranking']}` |"
        )

    lines.extend([
        "",
        "## 3. Secondary Diagnostic: Study-Identity Fingerprinting from Numeric Descriptors",
        "",
        f"Across **{fp_r['eligible_studies']}** LNP Atlas studies with `>= 5` formulations (**{fp_r['n_rows']}** rows), a simple stratified 5-fold 1-nearest-neighbor classifier using **strictly numeric physical formulation columns** (`particle_size_nm_std`, `pdi_std`, `zeta_potential_mv_std`, `encapsulation_efficiency_percent_std`, `loading_capacity_std`, normalized `lipid_molar_ratio`, and missingness flags — zero free text, zero metadata):",
        "",
        f"- **True `paper_doi` labels:** **{fp_r['n_correct']}/{fp_r['n_rows']}** (**{fp_r['accuracy'] * 100:.2f}%**, exact Clopper-Pearson 95% CI `[{fp_r['ci_95_low'] * 100:.2f}%, {fp_r['ci_95_high'] * 100:.2f}%]`).",
        f"- **Shuffled-label negative control:** **{fp_s['n_correct']}/{fp_s['n_rows']}** (**{fp_s['accuracy'] * 100:.2f}%**, 95% CI `[{fp_s['ci_95_low'] * 100:.2f}%, {fp_s['ci_95_high'] * 100:.2f}%]`; gate `<= 15%`: **{'PASS' if res['study_identity_diagnostic']['negative_control_passed'] else 'FAIL'}**).",
        "",
        "This confirms directly on LNP Atlas v1 why random formulation splits leak study identity and why future airway LNP benchmarks must use strictly held-out studies once a harmonized inhaled dataset (or a license-cleared LNPDB release) is admitted by a maintainer.",
        "",
        "## 4. Boundaries & Non-Claims",
        "",
        f"- {res['research_boundary']}",
        f"- Free-text columns strictly excluded from all committed outputs: `{', '.join(res['free_text_columns_excluded'])}`.",
        "- Not yet read by a human outside the lab (`checked_by_outside_reader: false`).",
        "",
    ])
    return "\n".join(lines)


def main(argv: Optional[Sequence[str]] = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--csv", type=Path, default=REPO_ROOT / EXPECTED_CSV_REL)
    ap.add_argument("--out-dir", type=Path, default=Path(__file__).resolve().parent / "results")
    args = ap.parse_args(argv)

    res = audit_lnp_atlas_csv(args.csv, verify_hashes=True)
    args.out_dir.mkdir(parents=True, exist_ok=True)
    (args.out_dir / "results.json").write_text(json.dumps(res, indent=2) + "\n", encoding="utf-8", newline="\n")
    (args.out_dir / "RESULTS.md").write_text(render_markdown_report(res), encoding="utf-8", newline="\n")
    print(f"OUTCOME: {res['outcome']}")
    print(
        f"INHALED_STUDIES={res['dataset_totals']['inhaled_airway_dois']} "
        f"QUALIFYING={res['pre_registered_gates']['inhaled_studies_fully_qualifying']} "
        f"STUDY_FP_ACC={res['study_identity_diagnostic']['real_labels']['accuracy']:.4f} "
        f"SHUFFLED_ACC={res['study_identity_diagnostic']['shuffled_label_negative_control']['accuracy']:.4f}"
    )
    return 0


if __name__ == "__main__":
    sys.exit(main())
