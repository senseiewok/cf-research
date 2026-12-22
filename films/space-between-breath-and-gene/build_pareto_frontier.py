#!/usr/bin/env python3
"""Deterministic Stage 0 Mucus-Diffusion Pareto Frontier & Structure Grounding Builder.

Canonicalizes the lab's mucus-diffusion transport kernels (Ogston/Amsden steric obstruction
with a separate rigid-throat gate, electrostatic mucin-adhesion shielding, and nebulizer
capillary shear survival) against normalized payload volume capacity, emitting:
  - films/space-between-breath-and-gene/mucus_diffusion_pareto.json
  - films/space-between-breath-and-gene/mucus_diffusion_pareto.sha256

All model parameters carry explicit `provenance_tier` (`assumed`, `physical_constant`, or
`public_registry`) and `source_location`. Public clinical trial constraint markers for
NCT05668741 (VX-522) and NCT06515002 (BI 3720931 / Lenticlair 1) are read verbatim from
`tools/trial_atlas/snapshot.json` with zero clinical efficacy claims or speculative mapping.

Pure Python standard library only. Deterministic output (identical SHA-256 across runs).
"""
from __future__ import annotations

import argparse
import hashlib
import json
import math
from pathlib import Path
from typing import Any

HERE = Path(__file__).resolve().parent
REPO_ROOT = HERE.parents[1]
DEFAULT_SNAPSHOT = REPO_ROOT / "tools" / "trial_atlas" / "snapshot.json"
DEFAULT_JSON_OUT = HERE / "mucus_diffusion_pareto.json"
DEFAULT_SHA_OUT = HERE / "mucus_diffusion_pareto.sha256"

DIAMETERS_NM: tuple[float, ...] = tuple(float(d) for d in range(30, 201, 10))
ABS_ZETA_MV: tuple[float, ...] = (0.0, 1.0, 2.0, 4.0, 6.0, 10.0, 15.0)
SHEAR_TAU_PA: tuple[float, ...] = (0.5, 2.0, 5.0, 10.0, 20.0, 40.0)
MESH_XI_NM: tuple[float, ...] = (80.0, 110.0, 160.0)

FIBER_RADIUS_NM = 3.5
ALPHA_ZETA_PER_MV = 0.22
SIGMA_BILAYER_N_M = 0.015
CA_CRIT = 0.25
SHELL_THICKNESS_NM = 10.0
MAX_DIAMETER_NM = 200.0

BOLTZMANN_J_K = 1.380649e-23
TEMP_K = 310.15
WATER_VISCOSITY_PA_S = 0.6913e-3

NLM_ATTRIBUTION = (
    "This product uses publicly available data from the U.S. National Library of Medicine (NLM), "
    "National Institutes of Health, Department of Health and Human Services; NLM is not responsible "
    "for the product and does not endorse or recommend this or any other product. "
    "ClinicalTrials.gov does not evaluate safety or efficacy; listing on the registry does not denote government endorsement."
)

PARAMETERS: dict[str, dict[str, Any]] = {
    "boltzmann_constant_j_k": {
        "value": BOLTZMANN_J_K,
        "unit": "J/K",
        "provenance_tier": "physical_constant",
        "source_location": "SI 2019 exact defining constant (CODATA)",
        "reason": "Stokes-Einstein free diffusivity scaling D_0 = k_B T / (6 pi eta r_p).",
    },
    "temperature_k": {
        "value": TEMP_K,
        "unit": "K",
        "provenance_tier": "assumed",
        "source_location": "Nominal physiological airway temperature 37.0 C (310.15 K)",
        "reason": "Standard physiological reference temperature used across lab transport models.",
    },
    "water_viscosity_pa_s": {
        "value": WATER_VISCOSITY_PA_S,
        "unit": "Pa*s",
        "provenance_tier": "assumed",
        "source_location": "Nominal pure-water viscosity at 37 C (0.6913 mPa*s; bulk sputum macro-viscosity is higher)",
        "reason": "Interstitial solvent viscosity baseline for local pore-scale Brownian diffusivity D_0.",
    },
    "mucin_fiber_radius_nm": {
        "value": FIBER_RADIUS_NM,
        "unit": "nm",
        "provenance_tier": "assumed",
        "source_location": "Illustrative mucin polymer strand half-thickness (chosen model geometry; matches tools/discovery/vx522_inhaled_lnp_mucus_diffusion.py)",
        "reason": "Assumed strand radius in the Amsden (1999, DOI 10.1021/ma980922a) obstruction exponent.",
    },
    "mesh_spacings_xi_nm": {
        "value": list(MESH_XI_NM),
        "unit": "nm",
        "provenance_tier": "assumed",
        "source_location": "Three illustrative assumed CF airway mucus pore spacings (80, 110, 160 nm; Button et al. 2012 DOI 10.1126/science.1223012 provides brush context only)",
        "reason": "Brackets tight dehydrated, intermediate, and looser mucus mesh regimes without claiming patient-specific measurement.",
    },
    "electrostatic_decay_alpha_per_mv": {
        "value": ALPHA_ZETA_PER_MV,
        "unit": "1/mV",
        "provenance_tier": "assumed",
        "source_location": "Illustrative symmetric shielding decay constant (chosen model parameter; not fitted to clinical data)",
        "reason": "Captures qualitative mucin electrostatic binding penalty as |zeta| moves away from neutral shielding.",
    },
    "bilayer_tension_n_m": {
        "value": SIGMA_BILAYER_N_M,
        "unit": "N/m",
        "provenance_tier": "assumed",
        "source_location": "Illustrative lipid bilayer interfacial tension 15 mN/m (matches tools/discovery/nebulizer_shear_stress_integrity.py)",
        "reason": "Sets capillary number Ca = tau_wall * r_p / sigma_bilayer under nebulizer shear.",
    },
    "critical_capillary_number": {
        "value": CA_CRIT,
        "unit": "dimensionless",
        "provenance_tier": "assumed",
        "source_location": "Illustrative vesicle rupture threshold Ca_crit = 0.25 (matches tools/discovery/nebulizer_shear_stress_integrity.py)",
        "reason": "Dimensionless shear-rupture scale for smooth shear survival exp(-(Ca / Ca_crit)^2).",
    },
    "carrier_shell_thickness_nm": {
        "value": SHELL_THICKNESS_NM,
        "unit": "nm",
        "provenance_tier": "assumed",
        "source_location": "Illustrative bilayer + PEG corona shell thickness (10.0 nm per wall, 20.0 nm total diameter overhead)",
        "reason": "Defines internal cargo diameter max(0, d_p - 2 * t_shell) for normalized volume capacity V_cap.",
    },
}

STRUCTURE_ANCHORS: list[dict[str, Any]] = [
    {
        "catalog_id": "rcsb-pdb-5uak",
        "pdb_id": "5UAK",
        "role": "Dephosphorylated, ATP-free wild-type human CFTR baseline (3.87 A)",
        "caveat": "Wild-type at residue 508; dephosphorylated apo conformation with R-domain helix in intracellular vestibule.",
        "primary_doi": "10.1016/j.cell.2017.02.024",
    },
    {
        "catalog_id": "rcsb-pdb-8eiq",
        "pdb_id": "8EIQ",
        "role": "Phosphorylated human F508del CFTR bound to elexacaftor/tezacaftor/ivacaftor and ATP/Mg (3.0 A)",
        "caveat": "Carries both F508del deletion and engineered E1371Q mutation; folded modulator-bound state, not clinical efficacy.",
        "primary_doi": "10.1126/science.ade2216",
    },
    {
        "catalog_id": "rcsb-pdb-9dw9",
        "pdb_id": "9DW9",
        "role": "Phosphorylated (E1371Q) human CFTR in complex with bovine PKA-C (2.8 A)",
        "caveat": "Isolate Chain A (human E1371Q CFTR) from co-resolved bovine PKA-C before rendering or coordinate comparisons; authors describe it as channel-open while an eLife reviewed preprint (105722) debates bottleneck closure.",
        "primary_doi": "10.1073/pnas.2409049121",
        "archive_filename": "9DW9.cif.gz",
        "archive_bytes": 333355,
        "archive_sha256": "29200610764a888e88ee423051f0dcf8597211607d3ebb727e21b3dbe7d61627",
    },
]


def evaluate_point(
    diameter_nm: float,
    abs_zeta_mv: float,
    shear_tau_pa: float,
    xi_nm: float,
) -> dict[str, Any]:
    """Evaluate a single deterministic transport design point."""
    r_p_nm = 0.5 * diameter_nm
    r_p_m = r_p_nm * 1.0e-9
    d0_m2_s = (BOLTZMANN_J_K * TEMP_K) / (6.0 * math.pi * WATER_VISCOSITY_PA_S * r_p_m)
    d0_um2_s = d0_m2_s * 1.0e12

    # Axis 1: Amsden (1999) smooth obstruction exponential + separate rigid-throat cutoff
    obstruction_ratio = (r_p_nm + FIBER_RADIUS_NM) / (xi_nm + 2.0 * FIBER_RADIUS_NM)
    d_steric_ratio = math.exp(-math.pi * (obstruction_ratio ** 2))
    c_pore_nm = xi_nm - diameter_nm
    rigid_throat_pass = c_pore_nm > 0.0

    # Axis 2: Symmetric electrostatic shielding factor (assumed illustrative decay)
    charge_transmission = math.exp(-ALPHA_ZETA_PER_MV * abs_zeta_mv)

    # Axis 3: Nebulizer capillary-number vesicle integrity
    capillary_number = (shear_tau_pa * r_p_m) / SIGMA_BILAYER_N_M
    shear_survival = math.exp(-((capillary_number / CA_CRIT) ** 2))

    # Objective 1: Net barrier + shear transmission (smooth product)
    net_transmission = d_steric_ratio * charge_transmission * shear_survival

    # Objective 2: Normalized internal payload volume capacity
    max_inner_d = MAX_DIAMETER_NM - 2.0 * SHELL_THICKNESS_NM
    inner_d = max(0.0, diameter_nm - 2.0 * SHELL_THICKNESS_NM)
    payload_capacity = (inner_d / max_inner_d) ** 3

    return {
        "diameter_nm": round(diameter_nm, 4),
        "abs_zeta_mv": round(abs_zeta_mv, 4),
        "shear_tau_pa": round(shear_tau_pa, 4),
        "xi_nm": round(xi_nm, 4),
        "d0_um2_s": round(d0_um2_s, 10),
        "d_steric_ratio": round(d_steric_ratio, 10),
        "c_pore_nm": round(c_pore_nm, 4),
        "rigid_throat_pass": rigid_throat_pass,
        "charge_transmission": round(charge_transmission, 10),
        "capillary_number": round(capillary_number, 10),
        "shear_survival": round(shear_survival, 10),
        "net_transmission": round(net_transmission, 10),
        "payload_capacity": round(payload_capacity, 10),
    }


def compute_pareto_indices(points: list[dict[str, Any]]) -> list[int]:
    """Return sorted indices of non-dominated rigid-throat-admissible points maximizing
    (net_transmission, payload_capacity)."""
    admissible = [i for i, pt in enumerate(points) if pt["rigid_throat_pass"]]
    frontier: list[int] = []
    for i in admissible:
        ti = points[i]["net_transmission"]
        ci = points[i]["payload_capacity"]
        dominated = False
        for j in admissible:
            if i == j:
                continue
            tj = points[j]["net_transmission"]
            cj = points[j]["payload_capacity"]
            if (tj >= ti and cj >= ci) and (tj > ti or cj > ci):
                dominated = True
                break
        if not dominated:
            frontier.append(i)
    return frontier


def load_public_trial_markers(snapshot_path: Path) -> list[dict[str, Any]]:
    """Extract verbatim public registry records for NCT05668741 and NCT06515002 from snapshot.json."""
    snap = json.loads(snapshot_path.read_text(encoding="utf-8"))
    by_nct = {s["nct_id"]: s for s in snap.get("studies", []) if isinstance(s, dict) and s.get("nct_id")}
    markers: list[dict[str, Any]] = []
    for nct_id, program_label in (
        ("NCT05668741", "VX-522 (inhaled CFTR mRNA LNP)"),
        ("NCT06515002", "BI 3720931 / Lenticlair 1 (inhaled lentiviral vector)"),
    ):
        rec = by_nct.get(nct_id)
        if rec is None:
            raise KeyError(f"Required public trial {nct_id} not found in {snapshot_path}")
        markers.append(
            {
                "nct_id": nct_id,
                "program_label": program_label,
                "registry_url": f"https://clinicaltrials.gov/study/{nct_id}",
                "brief_title": rec.get("brief_title"),
                "overall_status": rec.get("overall_status"),
                "why_stopped": rec.get("why_stopped"),
                "phases": rec.get("phases") or [],
                "start_date": rec.get("start_date"),
                "completion_date": rec.get("completion_date"),
                "lead_sponsor": rec.get("lead_sponsor"),
                "interventions": [
                    {
                        "name": iv.get("name"),
                        "type": iv.get("type"),
                    }
                    for iv in (rec.get("interventions") or [])
                    if isinstance(iv, dict)
                ],
                "provenance_tier": "public_registry",
                "source_location": "cf-research/tools/trial_atlas/snapshot.json (ClinicalTrials.gov API v2 snapshot)",
                "boundary_note": (
                    "Public registry metadata only. Exact formulation particle diameter, zeta potential, "
                    "and unpublished clinical efficacy outcomes are not stated on ClinicalTrials.gov and "
                    "are not mapped onto model coordinates."
                ),
            }
        )
    return markers


def build_payload(snapshot_path: Path = DEFAULT_SNAPSHOT) -> dict[str, Any]:
    regimes: list[dict[str, Any]] = []
    total_points = 0
    total_pareto_points = 0

    for xi_nm in MESH_XI_NM:
        shear_slices: list[dict[str, Any]] = []
        regime_pareto = 0
        for tau_pa in SHEAR_TAU_PA:
            pts = [
                evaluate_point(d_nm, zeta_mv, tau_pa, xi_nm)
                for d_nm in DIAMETERS_NM
                for zeta_mv in ABS_ZETA_MV
            ]
            frontier_idx = compute_pareto_indices(pts)
            frontier_pts = [pts[idx] for idx in frontier_idx]
            total_points += len(pts)
            regime_pareto += len(frontier_pts)
            total_pareto_points += len(frontier_pts)
            shear_slices.append(
                {
                    "shear_tau_pa": tau_pa,
                    "evaluated_count": len(pts),
                    "rigid_admissible_count": sum(1 for p in pts if p["rigid_throat_pass"]),
                    "pareto_count": len(frontier_pts),
                    "pareto_frontier": frontier_pts,
                }
            )
        regimes.append(
            {
                "xi_nm": xi_nm,
                "xi_provenance_tier": "assumed",
                "regime_pareto_count": regime_pareto,
                "shear_slices": shear_slices,
            }
        )

    return {
        "schema_version": 1,
        "artifact_id": "space-between-breath-and-gene-mucus-diffusion-pareto",
        "epistemic_boundary": (
            "Illustrative deterministic transport trade-off model (kind: model_value). "
            "Not clinical guidance, not medical advice, and not a prediction of clinical trial efficacy."
        ),
        "nlm_attribution": NLM_ATTRIBUTION,
        "model_components": {
            "obstruction_exponential": {
                "formula": "exp(-pi * ((r_p + r_f) / (xi + 2 * r_f))^2)",
                "citation": "Amsden (1999), Macromolecules, DOI 10.1021/ma980922a",
                "role": "Smooth steric obstruction ratio D_steric / D_0 in homogeneous hydrogels.",
            },
            "rigid_throat_cutoff": {
                "formula": "c_pore_nm = xi_nm - d_p > 0",
                "citation": "Separate modeling choice (not in Amsden 1999); marks hard steric exclusion.",
                "role": "Admissibility gate separating rigid pore caging from smooth exponential decay.",
            },
            "periciliary_brush_context": {
                "citation": "Button et al. (2012), Science, DOI 10.1126/science.1223012",
                "role": "Airway periciliary polymer brush separation context; xi_nm values remain assumed.",
            },
            "electrostatic_shielding": {
                "formula": "exp(-alpha_zeta * |zeta_mv|)",
                "citation": "Assumed illustrative mucin-binding shielding decay.",
                "role": "Qualitative electrostatic binding penalty away from neutral surface charge.",
            },
            "nebulizer_shear_survival": {
                "formula": "exp(-(Ca / Ca_crit)^2), Ca = tau_wall * r_p / sigma_bilayer",
                "citation": "Assumed illustrative capillary-number vesicle survival model.",
                "role": "Shear integrity penalty increasing with particle radius and wall shear stress.",
            },
            "payload_volume_capacity": {
                "formula": "((max(0, d_p - 2 * t_shell)) / (d_max - 2 * t_shell))^3",
                "citation": "Geometric internal sphere volume ratio with assumed shell thickness.",
                "role": "Normalized cargo-volume trade-off objective opposing small-diameter steric ease.",
            },
        },
        "grid_spec": {
            "diameters_nm": list(DIAMETERS_NM),
            "abs_zeta_mv": list(ABS_ZETA_MV),
            "shear_tau_pa": list(SHEAR_TAU_PA),
            "mesh_xi_nm": list(MESH_XI_NM),
            "points_per_mesh_regime": len(DIAMETERS_NM) * len(ABS_ZETA_MV) * len(SHEAR_TAU_PA),
            "total_evaluated_points": total_points,
            "total_pareto_points": total_pareto_points,
        },
        "parameters": PARAMETERS,
        "structure_anchors": STRUCTURE_ANCHORS,
        "public_trial_constraint_markers": load_public_trial_markers(snapshot_path),
        "regimes": regimes,
    }


def write_artifacts(
    json_out: Path = DEFAULT_JSON_OUT,
    sha_out: Path = DEFAULT_SHA_OUT,
    snapshot_path: Path = DEFAULT_SNAPSHOT,
) -> tuple[dict[str, Any], str]:
    payload = build_payload(snapshot_path=snapshot_path)
    canonical = json.dumps(payload, indent=2, sort_keys=True, ensure_ascii=False) + "\n"
    digest = hashlib.sha256(canonical.encode("utf-8")).hexdigest()
    json_out.write_text(canonical, encoding="utf-8", newline="\n")
    sha_out.write_text(f"{digest}  {json_out.name}\n", encoding="utf-8", newline="\n")
    return payload, digest


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description="Build deterministic SHA-256 mucus-diffusion Pareto JSON")
    ap.add_argument("--json-out", type=Path, default=DEFAULT_JSON_OUT)
    ap.add_argument("--sha-out", type=Path, default=DEFAULT_SHA_OUT)
    ap.add_argument("--snapshot", type=Path, default=DEFAULT_SNAPSHOT)
    args = ap.parse_args(argv)
    payload, digest = write_artifacts(args.json_out, args.sha_out, args.snapshot)
    gs = payload["grid_spec"]
    print(
        json.dumps(
            {
                "status": "OK",
                "total_evaluated_points": gs["total_evaluated_points"],
                "total_pareto_points": gs["total_pareto_points"],
                "sha256": digest,
                "json_out": args.json_out.as_posix(),
            },
            sort_keys=True,
        )
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
