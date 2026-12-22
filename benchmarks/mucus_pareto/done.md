# Done File — Coupled Airway Mucus & Nebulizer Shear Pareto Frontier (`T-0975`)

Pre-registered before running any sweep or generating `pareto_frontier.json` or `claim_ledger.json`.
Single computational source of truth for the 4K film *The Space Between the Breath and the Gene* (`T-0973`), Lean 4 formal invariants (`T-0976`), and the interactive web explorer (`T-0977`).

## Success test

1. **Canonical deterministic sweep (`tools/discovery/delivery_barrier_pareto.py`):** Composes the existing pure-stdlib mucus-barrier kernel (`tools/discovery/mucus_barrier_screener.py`, Flory PEG brush + Renkin steric exclusion + electrostatic partition + Stokes-Einstein transit) and vibrating-mesh shear stability kernel (`tools/discovery/mrna_lnp_nebulizer_shear_stability.py`, extensional/wall shear + bilayer tension + Fermi-Dirac rupture + respirable intact yield) across the fixed 924-point design grid below, computing:
   - The exact non-dominated 2-objective Pareto frontier maximizing `(mucus_crossing_margin = mcc_window_s / transit_time_s, respirable_intact_yield)` over feasible candidates (`steric_blocked == False`, `transit_time_s <= mcc_window_s`, `post_nebulization_diameter_nm < pore_diameter_nm`).
   - Explicit ruled-out dead-end zone counts (`STERICALLY_TRAPPED`, `ELECTROSTATICALLY_TRAPPED`, `CLEARED_BY_MCC`, `SHEAR_AGGREGATED_ABOVE_PORE`).
   - Public ClinicalTrials.gov v2 registry constraint markers (`NCT05668741` / VX-522 and `NCT06515002` / BI 3720931) reporting **strictly** what ClinicalTrials.gov v2 records (`overallStatus`, `whyStopped`, `enrollment`, `lastUpdatePostDate`, `completionDate`), with zero speculation.
   - Explicit epistemic labels on every field separating `MEASURED_SOURCE_BOUND`, `MODEL_VALUE`, and `ASSUMED_UNMEASURED`, plus a reproducible SHA-256 self-checksum of the canonical JSON payload.
2. **Independent second-method audit (`benchmarks/mucus_pareto/independent_pareto_audit.py`):** Zero shared imports from `delivery_barrier_pareto.py`, `mucus_barrier_screener.py`, or `mrna_lnp_nebulizer_shear_stability.py`. Independently re-derives every equation from physical constants and performs an independent brute-force $O(N^2)$ Pareto dominance check. Both methods must match on:
   - Exact total grid size (`924`), feasible count, dead-end breakdown counts, and Pareto frontier cardinality (`tolerance = 0`).
   - Maximum relative numerical discrepancy across all feasible `(transit_time_s, respirable_intact_yield, post_nebulization_diameter_nm)` values `<= 1e-9`.
3. **Planted-defect falsification controls:** `--planted-defect` must inject at least four controlled defects (missing steric exclusion clamp, inverted charge-sign asymmetry, dominated point smuggled onto Pareto frontier, corrupted payload SHA-256) and exit non-zero on every single defect.
4. **Form & repo gates:** `check_claim_ledger.py --git benchmarks/mucus_pareto/claim_ledger.json`, `tools/sources/check_catalog_fields.py`, `tools/sources/check_repo_organization.py`, and `unittest` suites under `benchmarks/mucus_pareto/` and `benchmarks/mucus_transport/` all exit `0`.

## Positive control

Before reading any frontier output, both independent implementations must reproduce two analytical positive controls:

1. **Hard steric wall (`d_p = 150 nm`, `d_pore = 140 nm`, neutral `zeta = 0.0 mV`, dense PEG `0.28 chains/nm^2`):** Because $d_p \ge d_{\text{pore}}$, Renkin steric factor $f_{\text{steric}} = 0.0$, $D_{\text{eff}} = 0.0$, `steric_blocked == True`, transit time is non-finite (`None` in JSON, `inf` internally), and the candidate is strictly excluded from the feasible set and Pareto frontier.
2. **Small neutral dense-PEG benchmark (`d_p = 60 nm`, `zeta = -2.0 mV`, `sigma_PEG = 0.28 chains/nm^2`, `PEG MW = 2.0 kDa`, `d_pore = 140 nm`, `L_mucus = 25 um`, `tau_MCC = 900 s`, canonical vibrating mesh `f = 117 kHz`, `A_vib = 2.5 um`, `chol = 40 mol%`, `helper = 10 mol%`, `PEG = 1.5 mol%`):** Must land in the `dense_brush` regime ($R_F / D \ge 1.5$), yield finite $f_{\text{steric}} = (1 - d_{\text{post}}/140)^2 > 0$, clear `25 um` mucus well inside `900 s` (`transit_time_s < 900.0`), and survive nebulizer shear with `respirable_intact_yield > 0.40`.

If either positive control fails in either method, the run aborts and no frontier artifact is emitted.

## Stopping rule

- **Fixed deterministic grid (no post-hoc tuning after seeing results):**
  - `initial_diameter_nm`: `[40, 55, 70, 85, 100, 115, 130, 145, 160, 180, 200]` (11 values)
  - `zeta_mv`: `[-25.0, -10.0, -5.0, 0.0, 5.0, 15.0, 30.0]` (7 values)
  - `peg_density_chains_nm2`: `[0.0, 0.08, 0.18, 0.28]` (4 values, covering bare/mushroom, transition, and dense brush at `2.0 kDa`)
  - `pore_diameter_nm`: `[100.0, 140.0, 220.0]` (3 values spanning severe-CF lower bound, CF sputum mean, and upper-range pore size from Suk et al. 2016 / Dawson et al. 2003)
  - Total grid points: `11 * 7 * 4 * 3 = 924` evaluations under canonical vibrating-mesh shear (`f = 117 kHz`, `A_vib = 2.5 um`, `d_exit = 3.8 um`, `L_mucus = 25.0 um`, `tau_MCC = 900.0 s`).
- **Budget & miss handling:** Single deterministic pass (zero stochastic seeds, zero parameter fitting). If any cross-check fails or a coupled assumption produces a non-physical artifact (e.g., post-nebulization coarsening exceeding pore diameter), record the attempt in `failures.jsonl`, keep every uncalibrated parameter tagged `ASSUMED_UNMEASURED`, and never promote a `model_value` to a clinical claim or `headline: true`.
