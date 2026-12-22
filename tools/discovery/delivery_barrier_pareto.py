#!/usr/bin/env python3
"""Coupled Airway Mucus Barrier & Vibrating-Mesh Shear Pareto Frontier (T-0975).

Canonical pure-stdlib deterministic sweep composing two existing cf-research kernels:
  1. `tools/discovery/mrna_lnp_nebulizer_shear_stability.py` (extensional & wall shear,
     Frankel-Acrivos bilayer tension, Fermi-Dirac rupture, post-nebulization coarsening,
     respirable intact yield).
  2. `tools/discovery/mucus_barrier_screener.py` (Flory PEG brush, Renkin steric
     hindrance, electrostatic mucin-adhesion partition, Stokes-Einstein transit across
     airway mucus against mucociliary clearance tau_MCC).

Outputs a deterministic, SHA-256 self-checksummed JSON artifact (`pareto_frontier.json`)
that serves as the single computational source of truth for:
  - T-0973: 4K flagship film *The Space Between the Breath and the Gene* (Act II)
  - T-0976: Lean 4 formal conservation/bound & Pareto-dominance invariants
  - T-0977: Video-first interactive web explorer on senseiewok.ai

Epistemic boundary (`cf-research-context`, `discovery-practice`):
  - Preclinical biophysical screening model only (Tier T2/T3). Not medical advice,
    not clinical guidance, and not a prediction of human efficacy or safety.
  - Every parameter and output is explicitly labeled `MEASURED_SOURCE_BOUND`,
    `MODEL_VALUE`, or `ASSUMED_UNMEASURED`.
  - Public ClinicalTrials.gov v2 markers report strictly what the registry states.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import math
import sys
from pathlib import Path
from typing import Any

ROOT = Path(__file__).resolve().parents[2]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from tools.discovery.mrna_lnp_nebulizer_shear_stability import (  # noqa: E402
    DEFAULT_CHOLESTEROL_MOL_PCT,
    DEFAULT_HELPER_LIPID_MOL_PCT,
    DEFAULT_PIEZO_AMPLITUDE_UM,
    DEFAULT_PIEZO_FREQ_KHZ,
    DEFAULT_PORE_EXIT_DIAMETER_UM,
    LnpFormulationParameters,
    MrnaLnpNebulizerShearStabilityModel,
    NebulizerMeshParameters,
)
from tools.discovery.mucus_barrier_screener import (  # noqa: E402
    BODY_TEMP_K,
    BOLTZMANN_K_J_PER_K,
    EO_KUHN_LENGTH_NM,
    EO_MONOMER_MW_DA,
    INTERSTITIAL_VISCOSITY_RATIO,
    MANDATORY_NOT_MODELED_IN_VIVO,
    MEASURED_BOUNDS,
    WATER_VISCOSITY_PA_S,
    VectorBiophysicalInput,
    evaluate_mucus_barrier,
)

# Pre-registered deterministic grid from benchmarks/mucus_pareto/done.md (924 points)
INITIAL_DIAMETERS_NM: tuple[float, ...] = (40.0, 55.0, 70.0, 85.0, 100.0, 115.0, 130.0, 145.0, 160.0, 180.0, 200.0)
ZETA_POTENTIALS_MV: tuple[float, ...] = (-25.0, -10.0, -5.0, 0.0, 5.0, 15.0, 30.0)
PEG_DENSITIES_CHAINS_NM2: tuple[float, ...] = (0.0, 0.08, 0.18, 0.28)
PORE_DIAMETERS_NM: tuple[float, ...] = (100.0, 140.0, 220.0)

DEFAULT_PEG_MW_KDA = 2.0
DEFAULT_MUCUS_THICKNESS_UM = 25.0
DEFAULT_MCC_WINDOW_S = 900.0
# Mapping assumed linear calibration: 0.28 chains/nm^2 <-> 1.50 mol% PEG2000-DMG
PEG_DENSITY_TO_MOL_PCT_FACTOR = 1.5 / 0.28

# Public ClinicalTrials.gov API v2 snapshot (fetched 2026-12-21; verbatim registry fields only)
PUBLIC_TRIAL_MARKERS: list[dict[str, Any]] = [
    {
        "nct_id": "NCT05668741",
        "program": "VX-522 (inhaled CFTR mRNA LNP)",
        "brief_title": "A Phase 1/2 Study of VX-522 in Participants With Cystic Fibrosis (CF)",
        "overall_status": "COMPLETED",
        "why_stopped": None,
        "phases": ["PHASE1", "PHASE2"],
        "enrollment_actual": 26,
        "start_date": "2023-02-27",
        "completion_date": "2026-09-09",
        "last_update_post_date": "2026-10-09",
        "source_url": "https://clinicaltrials.gov/study/NCT05668741",
        "registry_checked_on": "2026-12-21",
        "epistemic_label": "MEASURED_SOURCE_BOUND",
        "scope_note": "Public ClinicalTrials.gov v2 status record only; particle formulation parameters are proprietary and not stated in the registry.",
    },
    {
        "nct_id": "NCT06515002",
        "program": "BI 3720931 / Lenticlair 1 (inhaled pseudotyped lentiviral vector)",
        "brief_title": "A Study to Test How Well BI 3720931 is Tolerated and Whether it Improves Lung Function in People With Cystic Fibrosis (Lenticlair 1)",
        "overall_status": "TERMINATED",
        "why_stopped": "Sponsor decision",
        "phases": ["PHASE1", "PHASE2"],
        "enrollment_actual": 5,
        "start_date": "2024-11-04",
        "completion_date": "2026-02-03",
        "last_update_post_date": "2026-04-15",
        "source_url": "https://clinicaltrials.gov/study/NCT06515002",
        "registry_checked_on": "2026-12-21",
        "epistemic_label": "MEASURED_SOURCE_BOUND",
        "scope_note": "Public ClinicalTrials.gov v2 status record only; registry records whyStopped='Sponsor decision' without disclosing mechanism or biophysical parameters.",
    },
]

ASSUMED_UNMEASURED_PARAMETERS: dict[str, dict[str, Any]] = {
    "interstitial_viscosity_ratio": {
        "value": 3.5,
        "epistemic_label": "ASSUMED_UNMEASURED",
        "note": "Heuristic microviscosity multiplier in mucus_barrier_screener.py; not calibrated against patient sputum MPT.",
    },
    "peg_density_to_mol_pct_factor": {
        "value": round(PEG_DENSITY_TO_MOL_PCT_FACTOR, 6),
        "epistemic_label": "ASSUMED_UNMEASURED",
        "note": "Linear coupling anchoring 0.28 chains/nm^2 to 1.50 mol% PEG2000-DMG between mucus and shear kernels.",
    },
    "electrostatic_alpha_cationic_anionic": {
        "value": {"cationic": 0.22, "anionic": 0.12},
        "epistemic_label": "ASSUMED_UNMEASURED",
        "note": "Heuristic exponential mucin-binding slopes encoding stronger polyanionic trapping for +zeta > +5 mV.",
    },
    "charge_shield_factors": {
        "value": {"dense_brush": 0.25, "transition": 0.60, "mushroom_or_bare": 1.0},
        "epistemic_label": "ASSUMED_UNMEASURED",
        "note": "Stepwise zeta-shielding multipliers by Flory R_F/D regime (introduces C0 step transitions at 1.0 and 1.5).",
    },
    "nebulizer_operating_point": {
        "value": {
            "piezo_frequency_khz": DEFAULT_PIEZO_FREQ_KHZ,
            "vibration_amplitude_um": DEFAULT_PIEZO_AMPLITUDE_UM,
            "pore_exit_diameter_um": DEFAULT_PORE_EXIT_DIAMETER_UM,
            "cholesterol_mol_pct": DEFAULT_CHOLESTEROL_MOL_PCT,
            "helper_lipid_mol_pct": DEFAULT_HELPER_LIPID_MOL_PCT,
        },
        "epistemic_label": "ASSUMED_UNMEASURED",
        "note": "Canonical vibrating-mesh archetype held constant across the 924-point design grid.",
    },
}


def evaluate_coupled_point(
    initial_diameter_nm: float,
    zeta_mv: float,
    peg_density_chains_nm2: float,
    pore_diameter_nm: float,
    *,
    peg_mw_kda: float = DEFAULT_PEG_MW_KDA,
    mucus_thickness_um: float = DEFAULT_MUCUS_THICKNESS_UM,
    mcc_window_s: float = DEFAULT_MCC_WINDOW_S,
) -> dict[str, Any]:
    """Evaluate one coupled (shear -> coarsened diameter -> mucus barrier) design point."""
    peg_mol_pct = peg_density_chains_nm2 * PEG_DENSITY_TO_MOL_PCT_FACTOR
    mesh = NebulizerMeshParameters(
        piezo_frequency_khz=DEFAULT_PIEZO_FREQ_KHZ,
        vibration_amplitude_um=DEFAULT_PIEZO_AMPLITUDE_UM,
        pore_exit_diameter_um=DEFAULT_PORE_EXIT_DIAMETER_UM,
    )
    lnp = LnpFormulationParameters(
        initial_diameter_nm=initial_diameter_nm,
        cholesterol_mol_pct=DEFAULT_CHOLESTEROL_MOL_PCT,
        helper_lipid_mol_pct=DEFAULT_HELPER_LIPID_MOL_PCT,
        peg_lipid_mol_pct=peg_mol_pct,
    )
    shear_model = MrnaLnpNebulizerShearStabilityModel(mesh_params=mesh, lnp_params=lnp)
    mesh_state = shear_model.calculate_mesh_hydrodynamics()
    rupture = shear_model.calculate_bilayer_rupture(mesh_state)
    aerosol = shear_model.calculate_aerosol_delivery(mesh_state, rupture)

    post_d = rupture.post_diameter_nm
    respirable_yield = aerosol.net_respirable_intact_mrna_yield_pct / 100.0

    mucus = evaluate_mucus_barrier(
        VectorBiophysicalInput(
            diameter_nm=post_d,
            zeta_mv=zeta_mv,
            peg_density_chains_nm2=peg_density_chains_nm2,
            peg_mw_kda=peg_mw_kda,
            pore_diameter_nm=pore_diameter_nm,
            mucus_thickness_um=mucus_thickness_um,
            mcc_window_s=mcc_window_s,
        )
    )
    cm = mucus["computed_metrics"]
    steric_blocked = bool(cm["renkin_steric_factor"]["steric_blocked"])
    peg_regime = str(cm["peg_rf_over_d"]["regime"])
    # Compute full-precision transit time from imported screener constants and cross-check against rounded packet value
    shield = 0.25 if peg_regime == "dense_brush" else (0.60 if peg_regime == "transition_mushroom_to_brush" else 1.0)
    f_steric_exact = 0.0 if steric_blocked else (1.0 - post_d / pore_diameter_nm) ** 2
    excess_z = max(0.0, abs(zeta_mv * shield) - 5.0)
    alpha_z = 0.22 if zeta_mv > 5.0 else 0.12
    f_electrostatic = math.exp(-alpha_z * excess_z)
    d_water = (BOLTZMANN_K_J_PER_K * BODY_TEMP_K) / (6.0 * math.pi * WATER_VISCOSITY_PA_S * ((post_d * 1e-9) / 2.0))
    d_eff = d_water * f_steric_exact * (1.0 / INTERSTITIAL_VISCOSITY_RATIO) * f_electrostatic
    transit_s = ((mucus_thickness_um * 1e-6) ** 2) / (2.0 * d_eff) if d_eff > 1e-24 else None
    packet_transit = cm["mean_transit_time_s"]["value"]
    if transit_s is not None and packet_transit is not None and abs(round(transit_s, 2) - float(packet_transit)) > 0.02:
        raise RuntimeError(f"Transit parity drift vs mucus_barrier_screener packet: {transit_s} vs {packet_transit}")

    if steric_blocked:
        if initial_diameter_nm < pore_diameter_nm <= post_d:
            failure_mode = "SHEAR_AGGREGATED_ABOVE_PORE"
        else:
            failure_mode = "STERICALLY_TRAPPED"
    elif f_electrostatic < 0.15:
        failure_mode = "ELECTROSTATICALLY_TRAPPED"
    elif transit_s is None or transit_s > mcc_window_s:
        failure_mode = "CLEARED_BY_MCC"
    else:
        failure_mode = "FEASIBLE"

    feasible = (not steric_blocked) and (transit_s is not None) and (transit_s <= mcc_window_s) and (post_d < pore_diameter_nm)
    # Note: strictly aligned with done.md Success test #1 feasibility predicate
    if feasible and failure_mode == "ELECTROSTATICALLY_TRAPPED":
        # Track electrostatic trapping even if small enough to beat tau_MCC; keep feasible predicate exact to done.md
        pass
    crossing_margin = (mcc_window_s / transit_s) if (transit_s is not None and transit_s > 0.0) else 0.0

    return {
        "inputs": {
            "initial_diameter_nm": initial_diameter_nm,
            "zeta_mv": zeta_mv,
            "peg_density_chains_nm2": peg_density_chains_nm2,
            "peg_lipid_mol_pct": round(peg_mol_pct, 6),
            "pore_diameter_nm": pore_diameter_nm,
        },
        "shear": {
            "total_membrane_tension_mn_m": round(rupture.total_membrane_tension_mn_m, 12),
            "rupture_probability": round(rupture.rupture_probability, 12),
            "post_diameter_nm": round(post_d, 12),
            "respirable_intact_yield": round(respirable_yield, 12),
        },
        "mucus": {
            "peg_regime": cm["peg_rf_over_d"]["regime"],
            "renkin_steric_factor": round(f_steric_exact, 12),
            "steric_blocked": steric_blocked,
            "electrostatic_partition_factor": round(f_electrostatic, 12),
            "transit_time_s": round(transit_s, 12) if transit_s is not None else None,
            "mucus_crossing_margin": round(crossing_margin, 12),
        },
        "feasible": feasible,
        "failure_mode": failure_mode,
        "epistemic_label": "MODEL_VALUE",
    }


def compute_pareto_indices(records: list[dict[str, Any]]) -> list[int]:
    """Return sorted indices of non-dominated feasible points maximizing (mucus_crossing_margin, respirable_intact_yield)."""
    feasible_idxs = [i for i, r in enumerate(records) if r["feasible"]]
    # Sort descending by objective 1, then descending by objective 2 for O(N log N) sweep
    ordered = sorted(
        feasible_idxs,
        key=lambda i: (records[i]["mucus"]["mucus_crossing_margin"], records[i]["shear"]["respirable_intact_yield"]),
        reverse=True,
    )
    front: list[int] = []
    best_y = -1.0
    # Group ties in objective 1 so equal points are handled identically to strict dominance
    idx = 0
    while idx < len(ordered):
        x_val = records[ordered[idx]]["mucus"]["mucus_crossing_margin"]
        group = []
        while idx < len(ordered) and records[ordered[idx]]["mucus"]["mucus_crossing_margin"] == x_val:
            group.append(ordered[idx])
            idx += 1
        max_group_y = max(records[g]["shear"]["respirable_intact_yield"] for g in group)
        if max_group_y > best_y:
            for g in group:
                if records[g]["shear"]["respirable_intact_yield"] == max_group_y:
                    front.append(g)
            best_y = max_group_y
        elif max_group_y == best_y:
            # Dominated by an earlier strictly larger x_val with >= y_val -> skip
            pass
    return sorted(front)


def verify_positive_controls() -> dict[str, Any]:
    """Verify both pre-registered analytical positive controls from done.md before reading any frontier."""
    pc1 = evaluate_coupled_point(150.0, 0.0, 0.28, 140.0)
    if not (pc1["mucus"]["steric_blocked"] and pc1["mucus"]["renkin_steric_factor"] == 0.0 and pc1["mucus"]["transit_time_s"] is None and not pc1["feasible"]):
        raise RuntimeError(f"Positive control 1 (hard steric wall) failed: {pc1}")

    pc2 = evaluate_coupled_point(60.0, -2.0, 0.28, 140.0)
    if not (
        pc2["mucus"]["peg_regime"] == "dense_brush"
        and pc2["mucus"]["renkin_steric_factor"] > 0.0
        and pc2["mucus"]["transit_time_s"] is not None
        and pc2["mucus"]["transit_time_s"] < 900.0
        and pc2["shear"]["respirable_intact_yield"] > 0.40
        and pc2["feasible"]
    ):
        raise RuntimeError(f"Positive control 2 (small neutral dense-PEG benchmark) failed: {pc2}")

    return {
        "pc1_hard_steric_wall": {"passed": True, "point": pc1},
        "pc2_small_neutral_dense_peg": {"passed": True, "point": pc2},
    }


def canonical_payload_sha256(payload_without_hash: dict[str, Any]) -> str:
    """Deterministic SHA-256 over canonical sorted-key UTF-8 JSON."""
    encoded = json.dumps(payload_without_hash, sort_keys=True, separators=(",", ":"), ensure_ascii=False).encode("utf-8")
    return hashlib.sha256(encoded).hexdigest()


def build_pareto_artifact(done_md_path: Path) -> dict[str, Any]:
    """Run positive controls, full 924-point grid, Pareto frontier, and attach self-checksum."""
    controls = verify_positive_controls()
    done_text = done_md_path.read_text(encoding="utf-8").replace("\r\n", "\n")
    done_sha256 = hashlib.sha256(done_text.encode("utf-8")).hexdigest()

    records: list[dict[str, Any]] = []
    for pore in PORE_DIAMETERS_NM:
        for d0 in INITIAL_DIAMETERS_NM:
            for zeta in ZETA_POTENTIALS_MV:
                for peg in PEG_DENSITIES_CHAINS_NM2:
                    records.append(evaluate_coupled_point(d0, zeta, peg, pore))

    global_front_idxs = compute_pareto_indices(records)
    per_pore_fronts: dict[str, list[dict[str, Any]]] = {}
    for pore in PORE_DIAMETERS_NM:
        sub = [r for r in records if r["inputs"]["pore_diameter_nm"] == pore]
        sub_idxs = compute_pareto_indices(sub)
        per_pore_fronts[f"{int(pore)}nm"] = [sub[i] for i in sub_idxs]

    mode_counts: dict[str, int] = {}
    for r in records:
        mode = r["failure_mode"]
        mode_counts[mode] = mode_counts.get(mode, 0) + 1

    feasible_count = sum(1 for r in records if r["feasible"])
    summary = {
        "total_grid_points": len(records),
        "feasible_count": feasible_count,
        "ruled_out_count": len(records) - feasible_count,
        "failure_mode_counts": dict(sorted(mode_counts.items())),
        "global_pareto_count": len(global_front_idxs),
        "per_pore_pareto_counts": {k: len(v) for k, v in per_pore_fronts.items()},
        "max_mucus_crossing_margin": max(r["mucus"]["mucus_crossing_margin"] for r in records),
        "max_respirable_intact_yield_feasible": max((r["shear"]["respirable_intact_yield"] for r in records if r["feasible"]), default=0.0),
    }

    payload: dict[str, Any] = {
        "schema_version": 1,
        "task_id": "T-0975",
        "work": "Coupled Airway Mucus Barrier & Vibrating-Mesh Shear Pareto Frontier",
        "clinical_boundary": "Preclinical biophysical screening model only (Tier T2/T3). Not medical advice, not clinical guidance, and not a prediction of human efficacy or safety.",
        "done_file": "done.md",
        "done_sha256": done_sha256,
        "grid_spec": {
            "initial_diameter_nm": list(INITIAL_DIAMETERS_NM),
            "zeta_mv": list(ZETA_POTENTIALS_MV),
            "peg_density_chains_nm2": list(PEG_DENSITIES_CHAINS_NM2),
            "pore_diameter_nm": list(PORE_DIAMETERS_NM),
            "mucus_thickness_um": DEFAULT_MUCUS_THICKNESS_UM,
            "mcc_window_s": DEFAULT_MCC_WINDOW_S,
        },
        "measured_source_bounds": MEASURED_BOUNDS,
        "assumed_unmeasured_parameters": ASSUMED_UNMEASURED_PARAMETERS,
        "not_modeled_in_vivo": list(MANDATORY_NOT_MODELED_IN_VIVO),
        "public_trial_markers": PUBLIC_TRIAL_MARKERS,
        "positive_controls": controls,
        "summary": summary,
        "global_pareto_frontier": [records[i] for i in global_front_idxs],
        "per_pore_pareto_frontiers": per_pore_fronts,
        "grid_evaluations": records,
    }
    payload["payload_sha256"] = canonical_payload_sha256(payload)
    return payload


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description="Generate coupled delivery-barrier Pareto frontier JSON (T-0975).")
    ap.add_argument("--out", type=Path, default=ROOT / "benchmarks" / "mucus_pareto" / "pareto_frontier.json")
    ap.add_argument("--done", type=Path, default=ROOT / "benchmarks" / "mucus_pareto" / "done.md")
    ap.add_argument("--check", action="store_true", help="Verify existing JSON matches recomputed SHA-256 without rewriting.")
    args = ap.parse_args(argv)

    artifact = build_pareto_artifact(args.done)
    if args.check:
        if not args.out.is_file():
            print(f"FAIL: missing {args.out}", file=sys.stderr)
            return 1
        existing = json.loads(args.out.read_text(encoding="utf-8"))
        if existing.get("payload_sha256") != artifact["payload_sha256"]:
            print(
                f"FAIL: payload_sha256 mismatch (disk={existing.get('payload_sha256')} != computed={artifact['payload_sha256']})",
                file=sys.stderr,
            )
            return 1
        print(f"PASS: {args.out} verified (sha256={artifact['payload_sha256'][:16]}..., feasible={artifact['summary']['feasible_count']}/{artifact['summary']['total_grid_points']})")
        return 0

    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(json.dumps(artifact, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    print(
        f"WROTE {args.out} | sha256={artifact['payload_sha256'][:16]}... | "
        f"grid={artifact['summary']['total_grid_points']} | feasible={artifact['summary']['feasible_count']} | "
        f"global_pareto={artifact['summary']['global_pareto_count']} | per_pore={artifact['summary']['per_pore_pareto_counts']}"
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
