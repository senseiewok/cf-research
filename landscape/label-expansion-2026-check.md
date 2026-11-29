Status: proposed. Label wording read from the primary DailyMed pages on 2026-11-28, through a fetch summary, so the quotes are tier T1-pending until a person rechecks them against the page; the company release was read only through a mirror (tier T0). No figure in any other file has been changed.

# Check of the 2026 TRIKAFTA and ALYFTREK label expansion (task T-0956)

Date: 2026-11-28. Scope: what the current US labels say about variants, and every place in the lab and its sites that still quotes the older ineligible-genotype percentages. This note gives no clinical advice. People with CF should ask their care team about their own variants.

## 1. What the labels say (T1-pending: primary pages, read through a fetch summary)

Both labels are on DailyMed. Each quote is under 125 characters and cut from the Indications and Usage section.

| Label | Source and date | Quote |
|-|-|-|
| TRIKAFTA | DailyMed setid f354423a-85c2-41c3-a9db-0f3aee135d8d, "Revised: 3/2026" | "at least one variant in the cystic fibrosis transmembrane conductance regulator (CFTR) gene" |
| TRIKAFTA | same | "either responsive based on clinical and/or in vitro data (see Table 6) or results in production of CFTR protein" |
| ALYFTREK | DailyMed setid 7e635909-c6fd-4f0d-ae77-cdff03653a20, "Revised: 3/2026" | "adult and pediatric patients 6 years of age and older" |
| ALYFTREK | same | "who have a clinical diagnosis of CF and who have at least one variant" |
| ALYFTREK | same | "that is either responsive based on clinical and/or in vitro data or results in production of CFTR protein" |

Reading, in plain words: both indications now name two routes to eligibility, a variant that is responsive on clinical or in vitro data, or a variant that results in production of CFTR protein. On the quotes as read, the falsifier in the task spec (labels extend to no variant that produces protein) is not met for either label.

Not stated in the label text that was read (this covers only the text read, not a full-text search of either label):

- A sentence excluding variants that make no protein. That exclusion follows from the inclusion rule; it is not written out.
- A total count of eligible variants. The ALYFTREK label says "The list of responsive CFTR variants is non-exhaustive." The TRIKAFTA Table 6 total was not counted here and is not stated.
- Any percentage of people with CF who are covered. Not stated.

Limits of this read: the ALYFTREK page text is about 146,000 characters and only the first 100,000 were read, which covered Section 1. The label text was returned through a fetch summary, so the quotes should be rechecked against the page by a person before they are reused on a public page. The DailyMed page header also shows an "Updated" date that is the DailyMed posting date, not the label revision date.

## 2. What the company says (T0, company figures)

Source: Vertex release dated 2026-04-01, read through a text mirror (stocktitan.net). The primary pages (news.vrtx.com, investors.vrtx.com, businesswire.com) each returned HTTP 403 and were not read. These are company figures and have not been checked against FDA text or a registry.

- "approximately 95% of people with CF in the U.S. are now eligible for treatment with a CFTR modulator" (company estimate; its denominator and method are not stated in the lines read).
- "data from 564 variants demonstrating response to ALYFTREK and 521 variants demonstrating response to TRIKAFTA" (company counts; the labels as read do not state either total).
- "approximately 800 more people with a clinical diagnosis of CF in the U.S. are now eligible" (company estimate).
- "any variant that results in production of CFTR protein is now included in the ALYFTREK and TRIKAFTA labels" (company paraphrase of the label change; it is consistent with the label wording above, which is an eligibility criterion, and is not identical to it).

Eligibility on a label is not the same as benefit for a person. People with CF should ask their care team about their own variants.

## 3. What this means for the older figures

The older percentages are registry readings of 2024 and 2025 data (CFFPR 2024: 8.0% ineligible by genotype; CCFR 2024: 7.6% ineligible by age and genotype; ACFDR 2025: 5.8% adult and 11.5% pediatric). They describe who was eligible when those reports were written, before the March 2026 labels. They are not wrong as quotations of those reports. They can mislead when written in the present tense ("remain ineligible") or used as the size of the group a genetic therapy must reach. Which registry people moved from "ineligible" to "eligible" under the new wording is not stated by any source read here, and the 95% company estimate cannot be subtracted from a registry percentage (different denominators; see the Non-Pooling Invariant in `cf-research-context`). A registry report published after the label change is the right source for a new figure.

## 4. Places that quote the older figures (read-only scan, 2026-11-28)

Method: a text scan of the working checkouts for the four percentages next to a registry name, and for the phrases "ineligible by genotype", "ineligible by age and genotype", "genotype-ineligible", "completely ineligible" and "modulator-ineligible". "With figure" counts lines that carry one of 8.0, 7.6, 5.8 or 11.5. Lines are counted, not files, so a long line that repeats a figure counts once. Generated and copied text (folio builders and their built pages) counts in both places. The scan excludes git history, worktrees and `.lab-files`.

| Repo | Lines matched | With figure | Files with figure |
|-|-|-|-|
| cf-lab | 15 | 7 | 3 |
| cf-research | 106 | 68 | 29 |
| .ai (senseiewok.ai) | 147 | 120 | 36 |
| informatico.ai | 3 | 0 | 0 |
| cf-skills | 0 | 0 | 0 |

### cf-lab (edit follow-up in cf-lab)

- `AGENTS.md` line 14: "(`CFFPR 2024`: 8.0% ineligible by genotype; `CCFR 2024`: 7.6% by age/genotype; `ACFDR 2025`: 5.8% adult, 11.5% pediatric; see `cf-research-context`)" in the North Star.
- `.claude/skills/cf-research-context/SKILL.md` line 32 (the registry list with 8.0% and 7.6%), line 34 (the 29,314 denominator caution that quotes 8.0%), line 213 ("The modulator-ineligible Class I/nonsense/frameshift/splicing cohort"), and line 35 (the 2025 handout: 2,253 modulator-ineligible).
- `.claude/skills/cf-research-context/references/biophysical-index.md` line 111 (US, 8.0% "completely ineligible by genotype in 2024"), line 112 (Canada, 7.6%), line 114 (Australia, 5.8% adult and 11.5% pediatric).
- Generic wording only, no percentage: `tasks/BOARD.md` line 4113 and `tasks/board.json` line 22934 ("10-15% of patients ... ineligible for CFTR modulators", an older board rationale), `tasks/cf_tools/queue.json` line 22, `tasks/specs/T-0420.md` line 27, `tasks/specs/T-0423.md` lines 15 and 26, `tasks/specs/T-0444.md` line 19 (trial-population phrases).

### cf-research (edit follow-up in cf-research)

Dated records (mission-grounding notes, evidence, benchmark results, ledger) describe what was true on their date; they probably need a pointer to this note, not a rewrite.

- Landscape notes with the percentages: `landscape/multi-registry-eligibility-2026.md` (11 lines, including the diagram label line 34 "8.0% Ineligible in 2024"), `landscape/multi-registry-eligibility-claims.json` (4), `landscape/rare-genotype-trial-screening-2026.md`, `-claims.json` and `-evidence.txt`, `landscape/discovery-cross-disease-mechanistic-bridge.md` line 14, and `landscape/mission-grounding-2026-10-15`, `-10-21`, `-10-29`, `-11-02`, `-11-03`, `-11-06` (line 64: "8.0% (n = 2,551) remain completely ineligible by genotype"), `-11-07` (line 12: "between 8.0% and 11.5% of people with CF worldwide remain entirely ineligible"), `-11-08` (same sentence, line 14).
- Benchmarks: `benchmarks/early_phase_geographic_footprint/` (README line 19, done.md, the .py, results_2026-11-25.json) and `benchmarks/early_phase_masking_randomization/` (done.md, the .py, results_2026-11-24.json).
- Claim data: `data/cf_evidence_discipline_benchmark.json` (line 1777, the CCFR 7.6% claim), `data/cf_claim_support_critic_pairs.jsonl` (line 30), `ledger/predictions.jsonl` (line 17), `leads/LEADS.md` and `leads/leads.json`.
- Tools that embed the figures: `tools/curvature-screen/BRIEFING.md` (line 92), `tools/discovery/cf_frontier_math_physics_council_ledger.json` (line 6, north_star), `tools/discovery/round203_chem_mod_suptrna_lnp_bridge.py`, `round204_ehd_taylor_cbf_redosing_bridge.py`, `cross_domain_miner.py` (line 318, "~8-11.5% modulator-ineligible cohort"), and generic-phrase hits in several other `tools/discovery/` and `tools/trial_atlas/` files.
- Not a quote of our figure: `sources/downloads/txt/CFFPR_Annual_Data_Report_2024.txt` is a copy of the source report and must stay as printed.

### .ai, the senseiewok.ai site repo (public text; edit follow-up in that repo)

- Page text: `src/cf/ptc/g01` to `g10` `index.html` (line 206 in each; CCFR 7.6%, CFFPR 29,314 denominator), `src/cf/registries/index.html` (line 395, "8.0% ineligible in 2024", plus four more lines), `src/cf/trials/index.html` (line 293, "8.0% genotype-ineligible cohort"), `src/math/l05/index.html` (9 lines), `src/math/l10/index.html` (13 lines), `src/resources/index.html` (line 2074, "CFFPR 2024 (8.0% genotype-ineligible)").
- Scripts and data: `src/scripts/cf-hub-walkthroughs.js` (9), `registry-equity-explorer.js` (6; line 37 sets `ineligiblePct: 8.0`), `genotype-pathway-finder.js` (3), `cf-monograph-workbench.js` (line 237, a 100-square picture with 92 covered squares), `i18n-resources.js` (7) and its twin `data/i18n/es-MX.json` (7, the es-MX text), `src/data/registries-explorers.json`, `src/cf/data/cf_frontier_math_physics_council_ledger.json` (north_star), `docs/cffpr-waiting-claims.json`.
- Generated sources for those pages (change these, then rebuild): `tools/cf_folios/ptc/g01.py` to `g10.py`, `tools/cf_folios/math/l05.py` and `l10.py`, `tools/cf_folios/experiments.py`.

### informatico.ai

- No percentage. Three lines use the phrase "modulator-ineligible CF patients": `src/physics/p03/index.html` line 618, `src/es-mx/physics/p03/index.html` line 618, and the builder `tools/folios/physics/p03.py` line 298.

### cf-skills

- No match for the percentages or phrases.

## 5. Suggested follow-ups (one repo per change)

1. cf-lab: date-stamp the figures in `AGENTS.md` and `cf-research-context` ("as printed in the 2024 and 2025 reports; the March 2026 labels widened eligibility") and drop "remain ineligible" present-tense wording.
2. cf-research: add a pointer to this note in the dated landscape notes that use the present tense; rerun `check_claims.py` on the claim files.
3. senseiewok.ai (`.ai`): change the folio builders first, rebuild, and keep the es-MX text in step (the maintainer reviews Spanish).
4. A person should read the Vertex release on its primary page and re-read both label pages before any of this reaches public text. Table 6 of the TRIKAFTA label should be counted if a total is wanted.

## 6. Tier summary

| Item | Tier |
|-|-|
| Label indication quotes (section 1) | T1-pending (fetch summary; a person rechecks against the page) |
| Not-stated findings about the labels | T1-pending, limited to the text read |
| Vertex release figures (section 2) | T0, company figures, read through a mirror |
| Counts of places (section 4) | Tool output of a text scan on 2026-11-28; no person has reviewed the list |

No DOI or trial identifier is cited in this note.
