# Study-Held-Out Airway LNP Ranking Feasibility Audit (`PRED-0021`)

**Outcome:** `could_not_test` (fail-closed per pre-registered gates in `done.md`).
**Source:** `lnp-atlas-seo-2025` (`SHA-256: 624ba8424cc89855251ff20d8a3edf81f36e87a89b0f8c789c375860bbe83cb0`, `1,785,032` bytes). Seo, Song and Baek, LNP Atlas Database v1, Zenodo, https://doi.org/10.5281/zenodo.17243733, CC BY 4.0 (license: https://creativecommons.org/licenses/by/4.0/).
**Dose boundary:** Dose is a model setting, not a measured dose: not an inhaled deposited dose in people and not an in-vitro applied dose. The rescue verdict is a threshold inside the model, not a clinical outcome.

## 1. Pre-Registered Completeness Gate Summary

- Total LNP Atlas v1 records audited: **1,092** formulations across **62** unique DOIs.
- Lung/pulmonary/airway-mentioning studies: **13** DOIs (**265** rows).
- Strictly **inhaled / nebulized / intratracheal** airway studies: **3** DOIs (**93** rows); the other **10** lung-mentioning studies (**172** rows) are systemic intravenous/intramuscular or unstated-route studies and are excluded from the airway mucus-crossing test.
- Inhaled studies supplying `>= 5` rows with both `particle_size_nm_std` and `zeta_potential_mv_std`: **2** / `3` required.
- Inhaled studies also supplying per-formulation numeric bioactivity text: **1** / `3` required.
- Lung studies mentioning `pKa` (for the pre-specified lipid-`pKa`-only baseline): **0** (`0` lung rows; `1/1092` database-wide).
- Inhaled studies passing all pre-registered single-unit harmonized lung-expression gates: **0** / `3` required.

### Why `could_not_test`

- Only 2/3 inhaled/nebulized studies supply both particle_size_nm_std and zeta_potential_mv_std (>=5 formulations).
- Only 1/3 inhaled/nebulized studies have >= 5 rows with both physical inputs and per-formulation numeric bioactivity tokens (10.1038/s41551-021-00786-x (2/59 numeric-token rows, 8 unique bio strings); https://doi.org/10.1016/j.ijpharm.2023.123050 (0/22 numeric-token rows, 4 unique bio strings)).
- 0/13 lung studies (0 lung rows; 1/1092 database-wide) mention pKa for the pre-specified lipid-pKa-only baseline.
- 0/3 inhaled/nebulized studies meet all pre-registered completeness and single-unit harmonized lung-expression gates.

## 2. Per-Study Lung Feasibility Table (Aggregate Counts Only; Zero Free-Text Published)

| Paper DOI | Rows | Route Class | Size | Zeta | Both | pKa | Numeric Bio Rows | Unique Bio Strings | Unit Tags | Qualifies? |
| --- | ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: | --- | --- |
| `https://doi.org/10.1038/s41467-024-45422-9` | 97 | `systemic_or_other` | 96 | 96 | 96 | 0 | 97 | 9 | cre, gfp, mg/kg, tdtomato | `False` |
| `10.1038/s41551-021-00786-x` | 59 | `inhaled_airway` | 56 | 0 | 0 | 0 | 2 | 8 | fold | `False` |
| `https://doi.org/10.1016/j.ijpharm.2023.123050` | 22 | `inhaled_airway` | 21 | 21 | 21 | 0 | 0 | 4 | luciferase | `False` |
| `10.1021/acsnano.8b03640` | 16 | `systemic_or_other` | 16 | 0 | 0 | 0 | 16 | 1 | mg/kg | `False` |
| `10.1002/btm2.10580` | 12 | `inhaled_airway` | 8 | 8 | 8 | 0 | 12 | 11 | cre, fold, mg/kg, ng, rlu | `False` |
| `10.1016/j.jconrel.2019.10.028` | 12 | `systemic_or_other` | 12 | 12 | 12 | 0 | 0 | 1 | none | `False` |
| `10.1002/smll.201805097` | 11 | `systemic_or_other` | 11 | 0 | 0 | 0 | 11 | 4 | luciferase, mg/kg | `False` |
| `10.1126/sciadv.abc2315` | 10 | `systemic_or_other` | 10 | 0 | 0 | 0 | 10 | 8 | fold, mg/kg | `False` |
| `https://doi.org/10.1038/s41467-024-50093-7` | 9 | `route_unstated` | 9 | 3 | 3 | 0 | 9 | 2 | mg/kg | `False` |
| `https://doi.org/10.1038/s41563-020-00886-0` | 7 | `systemic_or_other` | 2 | 0 | 0 | 0 | 7 | 7 | cre, mg/kg, photons/s, tdtomato | `False` |
| `10.1126/sciadv.aba1028` | 5 | `route_unstated` | 4 | 0 | 0 | 0 | 5 | 5 | fold, gfp, luciferase, ng | `False` |
| `https://doi.org/10.1016/j.jconrel.2021.11.022` | 4 | `systemic_or_other` | 0 | 0 | 0 | 0 | 4 | 4 | fold, mg/kg | `False` |
| `10.1073/pnas.1209367109` | 1 | `systemic_or_other` | 1 | 0 | 0 | 0 | 1 | 1 | fold | `False` |

## 3. Secondary Diagnostic: Study-Identity Fingerprinting from Numeric Descriptors

Across **51** LNP Atlas studies with `>= 5` formulations (**1048** rows), a simple stratified 5-fold 1-nearest-neighbor classifier using **strictly numeric physical formulation columns** (`particle_size_nm_std`, `pdi_std`, `zeta_potential_mv_std`, `encapsulation_efficiency_percent_std`, `loading_capacity_std`, normalized `lipid_molar_ratio`, and missingness flags — zero free text, zero metadata):

- **True `paper_doi` labels:** **906/1048** (**86.45%**, exact Clopper-Pearson 95% CI `[84.23%, 88.47%]`).
- **Shuffled-label negative control:** **47/1048** (**4.48%**, 95% CI `[3.31%, 5.92%]`; gate `<= 15%`: **PASS**).

This confirms directly on LNP Atlas v1 why random formulation splits leak study identity and why future airway LNP benchmarks must use strictly held-out studies once a harmonized inhaled dataset (or a license-cleared LNPDB release) is admitted by a maintainer.

## 4. Boundaries & Non-Claims

- Preclinical computational biophysical simulation; research, not medical advice. No clinical efficacy or therapeutic safety claim is made.
- Free-text columns strictly excluded from all committed outputs: `synthesis_info, bioactivity_profile, nucleic_acid_sequence`.
- Not yet read by a human outside the lab (`checked_by_outside_reader: false`).
