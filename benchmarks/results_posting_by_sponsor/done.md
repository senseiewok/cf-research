# Done file: results posting by lead-sponsor class in US drug trials for Cystic Fibrosis (`PRED-0019`)

Committed on `feat/sentinel-research-sync` before any ClinicalTrials.gov request for this cohort, and before `ledger.json` exists.
Independent open-source registry benchmark. It reads ClinicalTrials.gov API v2 metadata only. It is not a legal compliance determination under FDAAA 801 or 42 CFR Part 11, it says nothing about any trial's findings, and it is not clinical guidance. ClinicalTrials.gov does not evaluate safety or efficacy; listing on the registry does not denote government endorsement.

## Prediction (copied unchanged from `.loop-logs/last-research-audit.json`, 2026-11-28)

Among Cystic Fibrosis interventional trials on ClinicalTrials.gov API v2 with phase PHASE2, PHASE3, PHASE2/PHASE3 or PHASE4, overallStatus COMPLETED or TERMINATED, primaryCompletionDate from 2017-01-18 through 2024-06-30, at least one United States facility, and oversightModule.isFdaRegulatedDrug true, trials whose leadSponsor.class is INDUSTRY have posted results (hasResults true) in a higher proportion than trials with any other lead-sponsor class, with one-sided Fisher exact p < 0.05 and a Newcombe-Wilson 95% risk-difference lower bound > 0.

Refuted if: industry proportion <= non-industry proportion, or one-sided Fisher p >= 0.05, or Newcombe-Wilson 95% lower bound <= 0. Fewer than 10 trials in either arm ends the test as "could not test: too few trials", not a refutation.

## Data and fetch

- Source: `clinicaltrials-gov` in `sources/catalog.yaml` (API v2, at most 1 request per second, through the `cf-evidence-loop` `Client`).
- One paged search, run once after this file is committed: `GET studies` with `query.cond = cystic fibrosis`, `filter.advanced = AREA[StudyType]INTERVENTIONAL AND AREA[LocationCountry]"United States" AND AREA[PrimaryCompletionDate]RANGE[2017-01-01,2024-06-30]`, `pageSize = 1000`, following `nextPageToken` until it is absent. The server query only narrows the download; the rules below decide membership.
- Kept per study, stripped of everything else in memory before writing to disk: `nctId`, `studyType`, `conditions`, `phases`, `overallStatus`, `primaryCompletionDateStruct.date`, `leadSponsor.class`, `isFdaRegulatedDrug`, `hasResults`, and the de-duplicated list of `locations[].country` strings. No facility names, cities, contacts or officials are written. The frozen file is `results_posting_fixture_2026-11-29.json` with its SHA-256 and the NLM sentence above.

## Membership rules (all must hold; applied in code to every downloaded record)

1. `studyType == "INTERVENTIONAL"`.
2. At least one entry of `conditionsModule.conditions`, case-folded, contains `cystic fibrosis`.
3. The set of `designModule.phases` is exactly one of `{PHASE2}`, `{PHASE3}`, `{PHASE2, PHASE3}`, `{PHASE4}`. `{PHASE1, PHASE2}` and anything else is out, and its count is logged.
4. `overallStatus` is `COMPLETED` or `TERMINATED`.
5. `primaryCompletionDateStruct.date` lies from `2017-01-18` through `2024-06-30` inclusive. A month-only date `YYYY-MM` is read as the first day of that month. A missing date is out, and its count is logged.
6. At least one `locations[].country` equals `United States` exactly.
7. `oversightModule.isFdaRegulatedDrug is True`. Missing or false is out, and the missing count is logged separately.

Arms: `INDUSTRY` when `leadSponsor.class == "INDUSTRY"`; `OTHER` for every other class (`NIH`, `FED`, `OTHER_GOV`, `INDIV`, `NETWORK`, `OTHER`, `AMBIG`, `UNKNOWN`, missing). Outcome: top-level `hasResults is True`.

## Success test

`PRED-0019` is `supported` only if all hold on the frozen file:

1. Both arms have at least 10 trials (otherwise the outcome is `could not test: too few trials`).
2. `k_ind / n_ind > k_oth / n_oth`.
3. One-sided Fisher exact `P(X >= k_ind)` under the hypergeometric null, computed with exact fractions, is `< 0.05`.
4. Newcombe-Wilson (method 10, Wilson score intervals with z = 1.959963984540054) 95% two-sided lower bound on `p_ind - p_oth` is `> 0`.

Any other result is `refuted`.

## Positive controls (must pass before the frozen file is evaluated)

1. Fisher: industry 3/3 vs other 0/3 gives exactly `1/20`; a table with equal proportions (5/10 vs 5/10) gives p `> 0.5`.
2. Newcombe-Wilson method 10 on Newcombe's worked example 56/70 vs 48/80 gives `0.0524` to `0.3339` (to 4 decimals). The reference values were recorded by the driver from Newcombe (1998, Statistics in Medicine); the paper was not re-read this run.
3. Planted records: one record that fails each of rules 1 to 7 is excluded with the right reason, and one record that passes all seven is included.

## Second method

`independent_audit.py`, a separate file importing nothing from the benchmark script, re-reads the frozen file, re-applies the seven rules, and recomputes the counts (tolerance 0), the Fisher p as an exact fraction (tolerance 0) and the Newcombe-Wilson bounds with `decimal` at 50 digits (tolerance `1e-9`).

## Stopping rule

One fetch, one evaluation. No change to rules, arms, dates or thresholds after the counts are seen. A failed positive control, a non-HTTPS or non-`clinicaltrials.gov` response, or a missing `nextPageToken` page aborts before any outcome is recorded. The outcome, whatever it is, goes to `results_2026-11-29.json`, `ledger.json`, `failures.jsonl` (if refuted) and `ledger/predictions.jsonl`.
