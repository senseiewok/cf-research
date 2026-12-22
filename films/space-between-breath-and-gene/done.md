# Stage 0 Pre-Registration: *The Space Between the Breath and the Gene* — Mucus-Diffusion Pareto & Structure Grounding

**Status:** Pre-registered before running the deterministic Pareto sweep or generating `ledger.json`.
**Scope:** Grounding data package in `cf-research` supporting the 4K flagship science film and its interactive web explorer (`mucus_diffusion_pareto.json`, `mucus_diffusion_pareto.sha256`, `sources/catalog.yaml` entry `rcsb-pdb-9dw9`, and `ledger.json`). Research and educational transport modeling only — not medical advice and no clinical efficacy claim.

## Success test

All four scripted checks must pass with exit code `0`:

1. **Structure & citation admission:** `sources/catalog.yaml` admits `rcsb-pdb-9dw9` (with its verified `29200610764a888e88ee423051f0dcf8597211607d3ebb727e21b3dbe7d61627` SHA-256 and Chain A isolation note separating human E1371Q CFTR from co-resolved bovine PKA-C), and `tools/sources/test_check_catalog_fields.py` + `tools/claims/check_anti_hallucination.py` exit `0`.
2. **Deterministic SHA-256 Pareto artifact:** `build_pareto_frontier.py` evaluates a fixed 3-axis transport grid (`diameter_nm` in `30..200` step `10` [18 values] × `abs_zeta_mv` in `[0, 1, 2, 4, 6, 10, 15]` [7 values] × `shear_tau_pa` in `[0.5, 2.0, 5.0, 10.0, 20.0, 40.0]` [6 values] = `756` design points per mesh regime across 3 assumed mucus mesh spacings `xi_nm` in `[80.0, 110.0, 160.0]` nm, totaling `2,268` evaluations) and writes canonical sorted JSON `mucus_diffusion_pareto.json` plus matching `mucus_diffusion_pareto.sha256`. Every model parameter carries an explicit `provenance_tier` (`assumed`, `physical_constant`, or `public_registry`) and non-empty `source_location`. Re-running the generator reproduces the exact SHA-256 byte-for-byte.
3. **Independent zero-shared-import verification:** `audit_pareto_frontier.py` (which imports nothing from `build_pareto_frontier.py`) independently recomputes every steric obstruction factor, electrostatic transmission factor, nebulizer capillary shear survival factor, payload capacity factor, and exact pairwise Pareto dominance relation, confirming:
   - exact integer agreement (`tolerance = 0`) on total evaluated points and non-dominated Pareto frontier counts in every `(xi_nm, shear_tau_pa)` regime;
   - floating-point agreement within `1e-9` on every exported metric;
   - byte-for-byte SHA-256 match against `mucus_diffusion_pareto.sha256`;
   - verbatim match of the public registry constraint markers (`NCT05668741` VX-522 and `NCT06515002` BI 3720931 / Lenticlair 1) against `tools/trial_atlas/snapshot.json` with explicit non-extrapolation disclaimers.
4. **Discovery-practice ledger check:** `check_claim_ledger.py --git films/space-between-breath-and-gene/ledger.json` exits `0`, verifying strict git commit order (`done.md` committed strictly before `ledger.json`) and exact `done_sha256`.

## Positive control

Before accepting any sweep output:

1. **Physical boundary & monotonicity controls:** In `audit_pareto_frontier.py` and `test_pareto_grounding.py`, confirm that:
   - at fixed `xi_nm` and `r_f_nm`, increasing `diameter_nm` strictly decreases steric transmission `D_steric / D_0` and strictly increases normalized payload volume capacity `V_cap` (once `diameter_nm > 2 * t_shell_nm`);
   - increasing `|zeta_mv|` strictly decreases electrostatic transmission `T_charge`;
   - increasing `shear_tau_pa` strictly decreases shear survival `S_shear`;
   - the separate rigid-throat gate `c_pore_nm = xi_nm - diameter_nm > 0` flips sign at `diameter_nm == xi_nm` while the Amsden obstruction exponential remains strictly positive.
2. **Planted-defect failure control (`--planted-defect`):** Running `python audit_pareto_frontier.py --planted-defect` injects a dominated point into the Pareto frontier and blanks a parameter `provenance_tier`; the verifier MUST detect both defects and exit non-zero (`1`).

## Stopping rule

1. Run the fixed `756 × 3 = 2,268`-point deterministic grid once. No parameters, cutoffs, or trial markers may be tuned after inspecting outputs to match any clinical outcome or desired frontier shape.
2. If `build_pareto_frontier.py` and `audit_pareto_frontier.py` disagree beyond `1e-9` or on any Pareto membership index, log the discrepancy in `failures.jsonl`, fix the defect, and re-run (capped at 2 repair iterations).
3. All transport sweep values remain `kind: "model_value"` with `headline: false`; only exact structural/reproducibility counts backed by two independent scripts may carry `kind: "constructed"` and `headline: true`.
