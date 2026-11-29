# done.md: count-only ChEMBL feasibility look for CFTR potency data

Written 2026-11-29, before any ChEMBL data query (only the API's field-name schema was read). Revised once after a blind review of the first draft (also before any data query). Evidence tier T0 until a person outside the lab reads it. The maintainer approved this look in chat on 2026-11-29 ("Count-only ChEMBL look"). No prediction row is opened; this is a feasibility record, not a test.

## Question
Is there enough public CFTR potency data in ChEMBL to run the parked "does a model trained on some compound series rank a held-out series better than similarity" test? The look answers only whether the data volume could support it. It trains, scores and compares nothing. A "could not test" result reads "not enough pChEMBL-grade data", not "not enough data" (see "What the filter drops").

## What is kept, and what is not
Kept: aggregate counts; one summary row per assay (assay id, document id, stratum tag, number of distinct parent compounds, the range and interquartile spread of the per-compound median pChEMBL values); one row per document (document id, type, journal, year, first author). Not kept, not committed, not printed: compound identifiers, structures, SMILES, any individual potency value, any raw page. Pages are read in memory, aggregated and discarded. The per-assay range is the spread of public measurements and, with an assay id, can be traced to its records; this is stated, not hidden. ChEMBL data are CC BY-SA 3.0 (catalog entry `chembl`): any committed table carries the ChEMBL release number and the attribution, and the maintainer decides whether any derived table may be committed.

## Source and access
`chembl` (admitted API, `sources/catalog.yaml`): `https://www.ebi.ac.uk/chembl/api/data/`, no key, at most one request per 1.2 seconds, up to 3 retries with doubling pauses, then stop and report. A generic client name is sent. The ChEMBL release is read from `status.json` and recorded.
Target: `CHEMBL4051`. **Fail closed:** the run stops unless the target record says its preferred name is "Cystic fibrosis transmembrane conductance regulator" and its organism is Homo sapiens.

## Paging and completeness
Activities are read with `order_by=activity_id`, `limit=1000`, following `page_meta.next`. The run asserts that the number of rows read equals `page_meta.total_count` and that activity ids are unique. If not, it writes no reading, records "incomplete" with the release number, and the look is not consumed (a corrected rerun is then the first look). A run stopped by errors or rate limits is also incomplete.

## Population and filters (frozen)
Activities for target `CHEMBL4051` with a non-null `pchembl_value` and `standard_relation` "=". (ChEMBL assigns pChEMBL only for potency-type records with standardised units and no blocking validity comment, so the relation filter is partly redundant; it is kept.) A compound is its `parent_molecule_chembl_id` (the molecule id if the parent is missing; the number of such fallbacks is reported). Within one assay, each parent compound's values are collapsed to their median pChEMBL before any range is computed.

## What the filter drops (reported, never added as a criterion)
For all activities on the target: counts by `standard_type` split by pchembl present or absent; counts by `data_validity_comment` value; counts by `standard_relation` among potency types (EC50, IC50, Potency, Ki, Kd, AC50); counts of `potential_duplicate` equal to 1. These say how much efficacy-only, censored and flagged data lie outside the frozen filter.

## Counts reported
1. Total activities; with pchembl; by `standard_type`.
2. Distinct assays and documents among the filtered activities; by `assay_type`; by assay variant (`assay_variant_mutation`, null counted as "none stated").
3. Per assay: distinct parent compounds, median-collapsed pchembl range and interquartile range, document id, and a **stratum tag**.
4. Per document (a batched read of the `document` endpoint for the ids found): `doc_type`, journal, year, first author (the text before the first comma of `authors`).
5. Feasibility counts (below).

### Stratum tag (frozen, deterministic)
Case-insensitive substring match on `assay_description`, tested in this order, first match wins:
1. empty or null description: "no description" (counted, never qualifying).
2. contains "potentiat" or "gating" or "temperature": **potentiator** (the last term keeps low-temperature-rescue set-ups with potentiators).
3. else contains "corrector" or "rescue" or "folding" or "trafficking" or "maturation": **corrector**.
4. else contains "inhibit" or "block" or "antagon": **inhibitor**.
5. else: "other".
Only the **potentiator** and **corrector** strata can satisfy the reading below; "inhibitor", "other" and "no description" are reported for information. The tag is a heuristic and is reported as such.

### Qualifying assay
At least 20 distinct parent compounds and a median-collapsed pchembl range of at least 1.0. Also reported, without adding a criterion: how many qualifying assays have an interquartile range of at least 0.5 (so a reader can see whether ranges come from one outlier).

## Pre-stated reading (fixed before any count is seen)
The parked test needs, in one stratum, at least 10 held-out series each with at least 20 compounds measured in one assay with at least 1 log of potency range. Documents are only a screening proxy for series: real series come from scaffold clustering, which can merge or split documents, and a single patent or deposition can hold many scaffolds while one laboratory can publish one scaffold across many documents. So the counts below are a screen, not a proof, in either direction.
- A **qualifying document** is one of `doc_type` "PUBLICATION" (journal article) contributing at least one qualifying assay in the stratum, counting only activities with `potential_duplicate` not equal to 1 (the assay must still qualify after removing duplicates). Patents and datasets (any other `doc_type`) are counted and reported separately and do not count toward the 10. The number of distinct first authors among qualifying documents is reported beside the count.
- **"Enough data to proceed to a pre-registered test":** in the potentiator or the corrector stratum, at least 10 qualifying documents.
- **"Could not test":** neither stratum reaches 5. The parked proposal stays parked and the ledger is not touched.
- **"Borderline":** the larger stratum has 5 to 9 qualifying documents. The maintainer decides; no one tunes the thresholds afterwards.
The thresholds, filters and keyword rules do not change after counts are seen. A defect found afterwards goes in `failures.jsonl`; a corrected rerun is a labelled second look.

## Success test
The script prints the counts above and writes `results/counts.json`; its aggregation functions pass the synthetic controls before any query is made, and the run refuses to start otherwise.

## Positive and failing controls (synthetic, before any query)
A synthetic activity table with known results must be reproduced exactly: a compound repeated within an assay counted once; a salt form and its parent counted once; per-compound medians before the range; a "<" relation row and a null-pchembl row dropped; an assay at 19 compounds failing and one at 20 passing; a range of 0.99 failing and 1.0 passing; potential-duplicate rows removed before the qualifying test; each tag rule landing in its stratum, including "temperature-rescued" (potentiator), "corrected for background" (not corrector), a description matching both "potentiat" and "rescue" (potentiator), a null description, and an inhibitor description; a patent document not counted toward the 10; paging with a duplicated activity id flagged incomplete; the target check failing for a wrong name. A planted defect (`--planted-defect` moves one expected count) must make the controls fail with a non-zero exit.

## Stopping rule
One complete look (`look_count` 1). If ChEMBL returns errors or rate-limit responses, wait and retry at most 3 times with doubling pauses, then stop and report as incomplete. No parameter, filter or threshold is changed after counts are seen.

## Not claimed
Nothing about drug design, efficacy or people. ChEMBL potency comes from many labs, cell systems and assay formats; a count says how much data exist, not that they are comparable. The data are not read for any compound-level purpose in this look.
