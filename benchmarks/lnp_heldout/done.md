# done.md: Study-Held-Out Airway LNP Ranking Feasibility & Model Benchmark (`benchmarks/lnp_heldout/`)

Written 2026-12-23 for `PRED-0021`. Evidence tier `T0` until read by a human outside the lab.

## Question

On published **inhaled / nebulized / intratracheal** lipid nanoparticle (LNP) airway-delivery data in the admitted public dataset `lnp-atlas-seo-2025` (LNP Atlas Database v1, Zenodo `https://doi.org/10.5281/zenodo.17243733`, CC BY 4.0), does the lab's biophysical airway transfection model (`tools/discovery/ali_airway_lnp_transfection_kinetics.py`, retaining `DOSE_LABEL`) rank formulations by measured lung expression better than a lipid-`pKa`-only baseline on a **study-held-out** (`paper_doi`) split — or do missing inputs, non-comparable units, and qualitative prose readouts require a fail-closed **`could_not_test`** verdict?

Secondary diagnostic (per `10.3390/pharmaceutics18111408` abstract warning that study identity can be detected from LNP features): across multi-formulation studies in LNP Atlas (`>= 5` rows with numeric physical descriptors), how accurately can a simple 1-nearest-neighbor classifier recover `paper_doi` from purely numeric physical columns alone under stratified 5-fold CV compared with a label-shuffled negative control?

## Data, License Limits & Dose Boundary

- **Admitted source:** `lnp-atlas-seo-2025` (`sources/downloads/lnp-atlas-2025/LNP_Atlas_DB_202509_v1.csv`, `1,785,032` bytes, MD5 `f77ec01fe88e16f558c09c41bcc10610`, SHA-256 `624ba8424cc89855251ff20d8a3edf81f36e87a89b0f8c789c375860bbe83cb0`). Attribution: Seo, Song and Baek, *LNP Atlas Database v1*, Zenodo, `https://doi.org/10.5281/zenodo.17243733`, CC BY 4.0 (`claim_label: unverified` in `sources/catalog.yaml` pending human read of the Zenodo record).
- **Strict catalog publication boundary:** Do **NOT** redistribute the CSV and do **NOT** commit or publish verbatim text from free-text columns (`synthesis_info`, `bioactivity_profile`, `nucleic_acid_sequence`). Only aggregate counts, unit/route tag histograms, and numeric statistics may be written to `results/`.
- **LNPDB status:** Held (`access: manual`, no data license stated on `lnpdb.molcube.com`); excluded until a person admits it.
- **Dose label (`DOSE_LABEL`):** Inherited verbatim from `tools/discovery/ali_airway_lnp_transfection_kinetics.py`: *"Dose is a model setting, not a measured dose: not an inhaled deposited dose in people and not an in-vitro applied dose. The rescue verdict is a threshold inside the model, not a clinical outcome."*

## Pre-Registered Eligibility & Outcome Rules (Fixed Before Outcome Inspection)

1. **Inhaled airway route isolation (strict):** Only studies whose route metadata indicate inhaled, nebulized, aerosolized, intratracheal, or intranasal airway delivery enter the airway ranking test. Intravenous (IV) lung-tropic LNPs (e.g., systemic SORT formulations), intramuscular LNPs, and unstated-route rows are strictly excluded from the airway-mucus-crossing cohort because `ali_airway_lnp_transfection_kinetics.py` models apical airway mucus diffusion and mucociliary clearance, not systemic vascular endothelial extravasation.
2. **Minimum matched-data gate (fail closed to `could_not_test`):** A valid study-held-out ranking test requires ALL of:
   - `>= 3` distinct inhaled/nebulized/intratracheal studies (`paper_doi`),
   - Each qualifying study containing `>= 5` distinct formulations with:
     - valid numeric `particle_size_nm_std` (hydrodynamic diameter in nm) AND valid numeric `zeta_potential_mv_std` (surface zeta potential in mV), both required physical inputs to `ali_airway_lnp_transfection_kinetics.py`,
     - valid numeric lipid `pKa` (required for the pre-specified lipid-`pKa`-only baseline), AND
     - per-formulation harmonized numeric lung-expression readouts in a single comparable unit within each study (not shared study-level qualitative prose templates).
3. **Outcome rules (when eligibility passes):**
   - Compute per-study Spearman rank correlation between predicted airway transfection score (`productive_epithelial_retention_fraction` / `percent_wildtype_rescue` from `ali_airway_lnp_transfection_kinetics.py`) vs measured lung expression, and identically for the lipid-`pKa`-only baseline (fit strictly on non-held-out training studies in leave-one-study-out folds).
   - Compute a 95% paired percentile bootstrap interval (`10,000` resamples, seed `20261223`) on mean held-out Spearman difference (`airway_model - pKa_baseline`).
   - **Supported** iff lower bound of the 95% CI `> 0` and all negative/planted-defect controls pass.
   - **Refuted** iff point estimate `<= 0` or the 95% CI includes `0` (upper bound `<= 0` or straddling `0`).
   - **`could_not_test`** iff any pre-registered eligibility gate above fails (no post-hoc dropping of zeta potential, no mixing IV systemic SORT studies into airway mucus crossing, no scraping qualitative prose into synthetic numbers).

## Controls & Planted Defects

1. **Planted Defect 1 (Route Contamination):** Injecting IV lung-tropic formulations into the inhaled cohort must be caught and excluded by the route filter.
2. **Planted Defect 2 (Prose / Missing-Field Leakage):** Feeding shared qualitative prose templates or rows missing `zeta_potential_mv_std` / `pKa` must fail closed to `could_not_test`.
3. **Planted Defect 3 (Free-Text License Guard):** Any serialized output containing raw `bioactivity_profile`, `synthesis_info`, or `nucleic_acid_sequence` payloads must fail the compliance check.
4. **Planted Defect 4 (Study-Identity Shuffle Negative Control):** Shuffling `paper_doi` labels on the numeric study-fingerprinting diagnostic must collapse stratified 5-fold 1-NN accuracy to chance (`<= 0.15`).
5. **Synthetic End-to-End Positive Control:** A synthetic 4-study (`10` formulations/study) nebulized dataset with complete `(size, zeta, pKa, harmonized_lung_rlu)` passes every gate and runs leave-one-study-out ranking + 95% paired bootstrap CI, proving the harness executes end-to-end when harmonized data is admitted.

## Stopping Rule & Non-Claims

One look (`look_count: 1`) on `lnp-atlas-seo-2025`. Nothing in this benchmark makes clinical, dosing, safety, or therapeutic efficacy claims.
