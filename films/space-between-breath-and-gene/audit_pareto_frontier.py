#!/usr/bin/env python3
"""Independent zero-shared-import verifier for mucus_diffusion_pareto.json.

Imports NOTHING from `build_pareto_frontier.py`. Independently recomputes every transport
axis using `decimal.Decimal` precision where appropriate plus direct pairwise Pareto
non-dominance checks, verifies byte-for-byte SHA-256 integrity, enforces explicit parameter
provenance (`provenance_tier` and non-empty `source_location`), checks monotonicity positive
controls, and verifies public trial markers verbatim against `tools/trial_atlas/snapshot.json`.

Supports `--planted-defect`, which injects a dominated point into the Pareto frontier and
blanks a parameter `provenance_tier`, failing closed with exit code 1.
"""
from __future__ import annotations

import argparse
from decimal import Decimal
import hashlib
import json
import math
from pathlib import Path
import sys
from typing import Any

HERE = Path(__file__).resolve().parent
REPO_ROOT = HERE.parents[1]
DEFAULT_JSON = HERE / "mucus_diffusion_pareto.json"
DEFAULT_SHA = HERE / "mucus_diffusion_pareto.sha256"
DEFAULT_SNAPSHOT = REPO_ROOT / "tools" / "trial_atlas" / "snapshot.json"

VALID_PROVENANCE_TIERS = frozenset({"assumed", "physical_constant", "public_registry", "empirical"})
TOL = 1.0e-9


def _independent_point(d_nm: float, zeta_mv: float, tau_pa: float, xi_nm: float) -> dict[str, Any]:
    """Independent recomputation using Decimal for exact geometry ratios and math.exp for exponentials."""
    d_dec = Decimal(str(d_nm))
    xi_dec = Decimal(str(xi_nm))
    rf_dec = Decimal("3.5")
    rp_dec = d_dec / Decimal("2")
    ratio = float((rp_dec + rf_dec) / (xi_dec + Decimal("2") * rf_dec))
    d_steric = math.exp(-math.pi * ratio * ratio)

    c_pore = float(xi_dec - d_dec)
    rigid_ok = c_pore > 0.0

    t_charge = math.exp(-0.22 * abs(zeta_mv))
    ca = float(Decimal(str(tau_pa)) * (rp_dec * Decimal("1e-9")) / Decimal("0.015"))
    s_shear = math.exp(-((ca / 0.25) ** 2))
    t_net = d_steric * t_charge * s_shear

    inner = max(Decimal("0"), d_dec - Decimal("20"))
    v_cap = float((inner / Decimal("180")) ** 3)
    return {
        "diameter_nm": d_nm,
        "abs_zeta_mv": zeta_mv,
        "shear_tau_pa": tau_pa,
        "xi_nm": xi_nm,
        "d_steric_ratio": d_steric,
        "c_pore_nm": c_pore,
        "rigid_throat_pass": rigid_ok,
        "charge_transmission": t_charge,
        "capillary_number": ca,
        "shear_survival": s_shear,
        "net_transmission": t_net,
        "payload_capacity": v_cap,
    }


def _check_monotonicity_controls() -> list[str]:
    errs: list[str] = []
    # Increasing diameter reduces d_steric and increases v_cap (for d > 20 nm)
    p50 = _independent_point(50.0, 0.0, 5.0, 110.0)
    p100 = _independent_point(100.0, 0.0, 5.0, 110.0)
    if not (p50["d_steric_ratio"] > p100["d_steric_ratio"] and p50["payload_capacity"] < p100["payload_capacity"]):
        errs.append("monotonicity control failed on diameter_nm")
    # Increasing |zeta| reduces charge_transmission
    z0 = _independent_point(60.0, 0.0, 5.0, 110.0)
    z4 = _independent_point(60.0, 4.0, 5.0, 110.0)
    if not (z0["charge_transmission"] > z4["charge_transmission"]):
        errs.append("monotonicity control failed on abs_zeta_mv")
    # Increasing shear reduces shear_survival
    s1 = _independent_point(60.0, 0.0, 2.0, 110.0)
    s2 = _independent_point(60.0, 0.0, 20.0, 110.0)
    if not (s1["shear_survival"] > s2["shear_survival"]):
        errs.append("monotonicity control failed on shear_tau_pa")
    # Rigid throat cutoff flips sign at d_p == xi while Amsden exponential stays positive
    below = _independent_point(100.0, 0.0, 5.0, 110.0)
    at_cut = _independent_point(110.0, 0.0, 5.0, 110.0)
    above = _independent_point(120.0, 0.0, 5.0, 110.0)
    if not (below["rigid_throat_pass"] and not at_cut["rigid_throat_pass"] and not above["rigid_throat_pass"]):
        errs.append("rigid-throat cutoff control failed around xi_nm")
    if not (above["d_steric_ratio"] > 0.0):
        errs.append("smooth obstruction exponential unexpectedly non-positive past rigid cutoff")
    return errs


def audit_artifact(
    json_path: Path = DEFAULT_JSON,
    sha_path: Path = DEFAULT_SHA,
    snapshot_path: Path = DEFAULT_SNAPSHOT,
    planted_defect: bool = False,
) -> tuple[list[str], dict[str, Any]]:
    failures: list[str] = []
    failures.extend(_check_monotonicity_controls())

    raw_bytes = json_path.read_bytes()
    actual_sha = hashlib.sha256(raw_bytes).hexdigest()
    expected_sha_line = sha_path.read_text(encoding="utf-8").strip()
    expected_sha = expected_sha_line.split()[0] if expected_sha_line else ""
    if actual_sha != expected_sha:
        failures.append(f"SHA-256 mismatch: file={actual_sha} vs sha256_file={expected_sha}")

    data = json.loads(raw_bytes.decode("utf-8"))

    if planted_defect:
        # Inject two controlled defects: (1) a dominated point onto the first frontier, (2) blank provenance_tier
        first_slice = data["regimes"][0]["shear_slices"][0]
        dominated_pt = _independent_point(50.0, 4.0, first_slice["shear_tau_pa"], data["regimes"][0]["xi_nm"])
        first_slice["pareto_frontier"].append(dominated_pt)
        data["parameters"]["mucin_fiber_radius_nm"]["provenance_tier"] = ""

    # 1. Verify parameter provenance records
    params = data.get("parameters") or {}
    if len(params) < 6:
        failures.append(f"expected >= 6 documented parameters, got {len(params)}")
    for pname, prec in params.items():
        tier = str((prec or {}).get("provenance_tier") or "").strip()
        loc = str((prec or {}).get("source_location") or "").strip()
        if tier not in VALID_PROVENANCE_TIERS:
            failures.append(f"parameter {pname} has invalid or missing provenance_tier: {tier!r}")
        if not loc:
            failures.append(f"parameter {pname} has empty source_location")

    # 2. Verify structure anchors include 9DW9 with Chain A isolation note and verified digest
    anchors = {a["pdb_id"]: a for a in data.get("structure_anchors") or [] if isinstance(a, dict) and a.get("pdb_id")}
    if "9DW9" not in anchors:
        failures.append("missing PDB 9DW9 in structure_anchors")
    else:
        a9 = anchors["9DW9"]
        if "chain a" not in str(a9.get("caveat") or "").lower():
            failures.append("PDB 9DW9 anchor missing Chain A isolation caveat")
        if a9.get("archive_sha256") != "29200610764a888e88ee423051f0dcf8597211607d3ebb727e21b3dbe7d61627":
            failures.append("PDB 9DW9 anchor archive_sha256 mismatch")

    # 3. Verify public trial markers verbatim against snapshot.json
    snap = json.loads(snapshot_path.read_text(encoding="utf-8"))
    by_nct = {s["nct_id"]: s for s in snap.get("studies", []) if isinstance(s, dict) and s.get("nct_id")}
    markers = {m["nct_id"]: m for m in data.get("public_trial_constraint_markers") or [] if isinstance(m, dict)}
    for nct_id in ("NCT05668741", "NCT06515002"):
        if nct_id not in markers:
            failures.append(f"missing public trial marker {nct_id}")
            continue
        m = markers[nct_id]
        ref = by_nct[nct_id]
        for field in ("brief_title", "overall_status", "why_stopped", "start_date", "completion_date", "lead_sponsor"):
            if m.get(field) != ref.get(field):
                failures.append(f"trial {nct_id} field {field} mismatch: {m.get(field)!r} != {ref.get(field)!r}")
        if m.get("provenance_tier") != "public_registry":
            failures.append(f"trial {nct_id} must carry provenance_tier='public_registry'")

    # 4. Independently recompute entire grid and exact Pareto frontiers
    gs = data.get("grid_spec") or {}
    diameters = [float(x) for x in gs.get("diameters_nm") or []]
    zetas = [float(x) for x in gs.get("abs_zeta_mv") or []]
    recomputed_total_pts = 0
    recomputed_pareto_pts = 0

    for reg in data.get("regimes") or []:
        xi_nm = float(reg["xi_nm"])
        for sl in reg.get("shear_slices") or []:
            tau_pa = float(sl["shear_tau_pa"])
            all_pts = [_independent_point(d, z, tau_pa, xi_nm) for d in diameters for z in zetas]
            recomputed_total_pts += len(all_pts)
            adm = [p for p in all_pts if p["rigid_throat_pass"]]
            # Exact independent non-dominance check
            expected_frontier: list[dict[str, Any]] = []
            for p in adm:
                dom = any(
                    (q["net_transmission"] >= p["net_transmission"] and q["payload_capacity"] >= p["payload_capacity"])
                    and (q["net_transmission"] > p["net_transmission"] or q["payload_capacity"] > p["payload_capacity"])
                    for q in adm
                    if q is not p
                )
                if not dom:
                    expected_frontier.append(p)
            recomputed_pareto_pts += len(expected_frontier)

            got_frontier = sl.get("pareto_frontier") or []
            if len(got_frontier) != len(expected_frontier):
                failures.append(
                    f"Pareto count mismatch at xi={xi_nm}, tau={tau_pa}: got {len(got_frontier)} != expected {len(expected_frontier)}"
                )
                continue
            # Also check no point in got_frontier is dominated by another point in got_frontier
            for idx_a, pa in enumerate(got_frontier):
                for idx_b, pb in enumerate(got_frontier):
                    if idx_a == idx_b:
                        continue
                    if (
                        pb["net_transmission"] >= pa["net_transmission"]
                        and pb["payload_capacity"] >= pa["payload_capacity"]
                        and (pb["net_transmission"] > pa["net_transmission"] or pb["payload_capacity"] > pa["payload_capacity"])
                    ):
                        failures.append(f"Dominated point found on frontier at xi={xi_nm}, tau={tau_pa}")
            # Numeric parity within TOL
            got_by_key = {(float(p["diameter_nm"]), float(p["abs_zeta_mv"])): p for p in got_frontier}
            for exp in expected_frontier:
                key = (float(exp["diameter_nm"]), float(exp["abs_zeta_mv"]))
                got = got_by_key.get(key)
                if got is None:
                    failures.append(f"Missing frontier key {key} at xi={xi_nm}, tau={tau_pa}")
                    continue
                for metric in ("d_steric_ratio", "charge_transmission", "shear_survival", "net_transmission", "payload_capacity"):
                    if abs(float(got[metric]) - float(exp[metric])) > TOL:
                        failures.append(f"Metric {metric} drift at xi={xi_nm}, tau={tau_pa}, key={key}")

    if recomputed_total_pts != gs.get("total_evaluated_points"):
        failures.append(f"total_evaluated_points mismatch: {recomputed_total_pts} != {gs.get('total_evaluated_points')}")
    if recomputed_pareto_pts != gs.get("total_pareto_points"):
        failures.append(f"total_pareto_points mismatch: {recomputed_pareto_pts} != {gs.get('total_pareto_points')}")

    summary = {
        "status": "FAIL" if failures else "PASS",
        "sha256": actual_sha,
        "recomputed_total_points": recomputed_total_pts,
        "recomputed_pareto_points": recomputed_pareto_pts,
        "failure_count": len(failures),
        "failures": failures,
    }
    return failures, summary


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description="Independent verifier for mucus_diffusion_pareto.json")
    ap.add_argument("--json", type=Path, default=DEFAULT_JSON)
    ap.add_argument("--sha", type=Path, default=DEFAULT_SHA)
    ap.add_argument("--snapshot", type=Path, default=DEFAULT_SNAPSHOT)
    ap.add_argument("--planted-defect", action="store_true")
    args = ap.parse_args(argv)
    failures, summary = audit_artifact(args.json, args.sha, args.snapshot, planted_defect=args.planted_defect)
    print(json.dumps(summary, sort_keys=True))
    return 1 if failures else 0


if __name__ == "__main__":
    raise SystemExit(main())
