# Done file: Does extended stop-codon context rank CFTR nonsense variants by readthrough better than stop identity plus the +4 nucleotide?

Status: pre-registered, written and committed before any CFTR readthrough value is read, scored or summarized. The pipeline, audits and tests are built on sequence columns, training rows and synthetic data only. `run_evaluation.py` has been tested on synthetic data and has not been run on the real workbook.

## Question

Toledano, Supek and Lehner 2024 measured stop-codon readthrough for thousands of nonsense variants in reporter cells, with eight readthrough-inducing compounds and an untreated control. Mangkalaphiban et al. 2024 showed that sequence context beyond the +4 nucleotide predicts readthrough in human cells. Does a sequence-context model trained without any CFTR rows rank the CFTR nonsense variants of that table better than the standard baseline does?

## The prediction (one, stated before the test)

A ridge model of local stop-codon sequence context (the baseline terms once, plus one-hot extra positions), trained only on non-CFTR rows of Supplementary Table 3, ranks the CFTR premature termination codons (PTCs) by measured readthrough with a higher Spearman correlation than a baseline of stop identity plus the +4 nucleotide, on the 76 CFTR mutation identifiers. The primary outcome is the per-row mean of the eight treated drug columns after per-drug standardization on training rows.

This tests ranking in a reporter assay. It does not test airway response or clinical response.

## Refutation and support conditions

The difference is Spearman(model) minus Spearman(baseline) on the 76 CFTR identifiers, with a 95% paired percentile bootstrap interval.

- Refuted: the upper bound of the interval is below 0.
- Supported: the lower bound of the interval is above 0.
- Otherwise inconclusive.
- The sign and the point difference are always reported.

Nothing is called a result until an identified human outside the lab has checked it (`ledger/README.md`).

## Prior art and the standard method

- Toledano, Supek and Lehner 2024, DOI `10.1038/s41588-024-01878-5` (scite `verify_papers`: verified, "Genome-scale quantification and prediction of pathogenic stop codon readthrough by small molecules", 2024).
- Mangkalaphiban et al. 2024, DOI `10.1038/s41467-024-46703-z` (scite `verify_papers`: verified, "Extended stop codon context predicts nonsense codon readthrough efficiency in human cells", 2024; scite flagged one later preprint whose discussion reports no +4 C enrichment in a neuronal dataset).
- Standard the model must beat: stop identity plus the +4 nucleotide. The published CF readthrough model is NOT run here. That is a limit of this test.

## Data and cleaning (decided before any CFTR outcome was seen)

Workbook: `sources/downloads/toledano-2024/41588_2024_1878_MOESM4_ESM.xlsx`, 10,227,370 bytes, SHA-256 `83b4661d839e7450abb3a4266a0dc7e94260fd100f9a6efcc6e2bd77683a5b64`, sheet `Supp_Table 3`. 11,674 data rows, 5,837 with a non-empty `mutation_identifier`. Columns used: `nt_seq`, `GENEINFO`, `mutation_identifier`, `stop_type`, `down_123nt`, `up_123nt`, eight drugs (FUr, Gentamicin, CC90009, G418, Clitocine, DAP, SJ6986, SRI) and `Untreated`.

1. Rows with an empty `mutation_identifier` are dropped.
2. A value that does not parse as a number is missing.
3. A training row (GENEINFO not CFTR) is kept for the primary outcome only if at least 6 of its 8 treated values are present. Its primary value is the mean of its available standardized treated values.
4. A CFTR identifier needs all eight treated values to enter the test.
5. Each drug column (and Untreated) is standardized with the mean and standard deviation of the non-CFTR training rows that remain after the leakage rule below. Mean-minus-Untreated is computed in these standardized units.
6. Row key: (GENEINFO, mutation_identifier). Repeated keys collapse by the mean within the training set. On the CFTR side they collapse to one value per identifier (76 units). The bootstrap unit and the metric unit are both the CFTR identifier. If the repeated rows of a CFTR identifier disagree, the number and size of disagreements are recorded in a descriptive table after the evaluation.

## Alignment (checked on sequence only, before the evaluation)

In every measured row but one the stop codon starts at 0-based index 72 of `nt_seq` (position +1 is index 72, the first base of the stop). The `stop_type` codon equals `nt_seq[72:75]` case-insensitively, `down_123nt` equals `nt_seq[75:78]` (+4 to +6) and `up_123nt` equals `nt_seq[69:72]` (-3 to -1). Counts from `readthrough_cftr.py align` on the real workbook: 5,837 measured rows, 1 fails all three checks (0.017%, far below the 1% limit). Sequence lengths are mixed (147 nt in 4,217 rows, 150 nt in 1,620 rows) with the stop at index 72 in both, so all window positions below exist in every row.

The fixed feature window, relative to the stop:

- Baseline: stop type (tga, tag, taa; 3 levels) plus the nucleotide at +4 (the first base after the stop, index 75).
- Model: the baseline terms once, plus one-hot nucleotides at positions -9 to -1 (indices 63 to 71) and +5 to +12 (indices 76 to 83). No interactions. This window is fixed and will not be tuned.

## Model, metric and interval

- Ridge regression, intercept unpenalized, lambda from the fixed grid [0.1, 1, 10, 100, 1000], chosen only by 5-fold cross-validation grouped by gene inside the training rows (fixed shuffle seed 20261129). Criterion: mean squared error of the primary outcome. Ties go to the larger lambda. Normal equations solved with the lab's own Gaussian elimination. The baseline uses the same ridge procedure on its own terms.
- Metric: Spearman correlation with average ranks for ties, on the 76 CFTR identifiers. The share of tied values is reported.
- Interval: paired percentile bootstrap resampling the 76 identifiers with replacement, 10,000 resamples, seed 20261129, 95% interval (2.5th and 97.5th percentiles).

## Could not test

The result is `could_not_test` if any of these holds: fewer than 60 CFTR identifiers with all eight values; a failed alignment check (more than 1% of measured rows fail); a failed planted-defect check; a failed leakage audit; a failed independent audit.

## Secondary results (descriptive only, never called supported)

Each of the eight drugs separately with Holm correction across the eight; the Untreated column; and mean-treated minus Untreated. Model versus baseline is reported on each. Treated and untreated readthrough are probably correlated, so a flat Untreated result does not show that the signal is drug specific. Untreated is NOT a pass or fail gate.

## Controls

1. Shuffled labels: the CFTR outcome labels are permuted across identifiers 200 times (predictions fixed; 500 bootstrap resamples per shuffle, because retraining the ridge on shuffled training labels 200 times is too slow in standard-library Python). Report the fraction of shuffles in which the interval's lower bound is above 0 (about 5% or fewer expected) and the fraction in which the model is ahead on the point estimate (about half expected). Built and tested on synthetic data.
2. Planted defects: swapping training labels between rows must make the pipeline fail its own sanity floor (the baseline's grouped-CV mean squared error must be at least 2% below that of an intercept-only model on the same folds; computed on training rows only); a CFTR row copied into training must be flagged by the leakage audit.
3. Leakage audit (run on sequences and keys before the evaluation: 369 of 5,753 non-CFTR rows share a 12-mer with a CFTR sequence, with 1 to 5 shared 12-mers each, and none carries a CFTR or ABCC7 label or a CFTR key): drop any training row sharing a 12-mer with any CFTR `nt_seq`; report how many were dropped and a summary of 12-mer overlap per training row; check that no training row has GENEINFO containing CFTR or ABCC7; check that no training key equals a CFTR key.
4. `independent_audit.py` re-implements ridge by normal equations, Spearman with average ranks and the bootstrap with zero shared imports from the main module (standard library only). A test requires agreement to 1e-9 on the ridge solution and the Spearman values on a synthetic fixture.

## Detectability, stated in advance

With 76 CFTR identifiers the standard error of a Spearman correlation is about 1/sqrt(n-1), roughly 0.115 near zero. The test can only detect a gain of roughly 0.17 to 0.28 (an estimate from the sampling variance of a rank correlation, not computed on these data), so "inconclusive" is the likeliest honest outcome.

With 76 CFTR identifiers the test can detect only a Spearman gain of roughly 0.2 or larger (estimate). If the interval includes 0 the data neither support nor refute that extended context helps for CFTR in this reporter system. No clinical or airway claim follows.

## Limits

- Reporter cells, not airway cells, and no patient data.
- CFTR is about 1.4% of rows.
- The published CF-specific model is not run.
- The supplementary file has no licence line of its own on the article page (the article is CC BY 4.0), so its catalog row stays manual and unverified. Only derived summary numbers may be published, never per-variant values or the workbook.
- Not medical advice.

## Ledger

No ledger row is written by this work. After the evaluation the lead appends one with `reader_kind` `model_family_unstated`, `checked_by_outside_reader` false, the interval fields, `data_family` `toledano2024-supp-table-3` and `look_count` 1.

## How to run

From the repository root, standard library only:

```
python -m unittest discover -s benchmarks/readthrough_cftr -v
python benchmarks/readthrough_cftr/readthrough_cftr.py align --workbook <path>
python benchmarks/readthrough_cftr/readthrough_cftr.py audit --workbook <path>
python benchmarks/readthrough_cftr/independent_audit.py --check
python benchmarks/readthrough_cftr/run_evaluation.py --workbook <path> --out <summary.json>   # lead only, after this file is committed
```

## Results (appended 2026-11-28 after the pre-registered run; nothing above this line was edited)

Run once with `run_evaluation.py` on the real workbook after the pre-registration was committed (look count 1). Verdict: **inconclusive**.

- Spearman on the CFTR identifiers: model 0.651, baseline 0.598. Difference (model minus baseline) +0.053, 95% paired percentile bootstrap interval [-0.070, +0.182] (10,000 resamples, seed 20261129, none skipped). The interval includes 0, so the data neither support nor refute that extended context helps for CFTR in this reporter system. The point estimate favours the model, which is not a finding by itself.
- Units: 74 CFTR identifiers had all eight treated values and entered the test, not the 76 named in the prediction. Two identifiers lacked a full set, which the pre-registered rule excludes. 74 is above the 60 floor, so the test ran. 5,003 training units remained after the leakage rule and the at-least-6-of-8 rule.
- Baseline predictions are nearly all tied (the tool reports a tied share of 0.986, because the baseline has only a few distinct values); model predictions had no ties.
- Ridge: lambda 10 for the model and 1 for the baseline; grouped cross-validated mean squared error 0.210 for the model, 0.257 for the baseline, 0.557 for an intercept-only model. The sanity floor passed (baseline gain 54%).
- Controls: alignment 1 of 5,837 measured rows failed (0.017%); the leakage audit passed (369 training rows dropped for a shared 12-mer, none with a CFTR or ABCC7 label or a CFTR key); the shuffled-label control found a supported interval in 4.5% of 200 shuffles and the model ahead on the point estimate in 60% (about half was expected, so that is a little high but within what 200 shuffles can produce by chance, which was not tested); the independent audit (7 of 7 checks) and the unit tests (including the planted-defect tests) were run separately before the run and passed; `run_evaluation.py` does not run them itself, so they are not enforced by the evaluation gate.
- Secondary, descriptive only: no single drug is distinguishable from 0 after Holm correction (smallest adjusted p 0.60); mean-treated minus Untreated difference +0.069, interval [-0.054, +0.195]; Untreated difference -0.092, interval [-0.228, +0.040]. Untreated is not a gate.
- Repeated CFTR identifiers: 7 identifiers appear more than once and all 7 disagree between their repeats, by a mean of 1.10 and a maximum of 1.97 standardized units. That is large next to the effect being tested and is one more reason the interval is wide.

Not a result yet: no person outside the agent loop has read this. Per-variant values are not published; the derived summary is not stored in the repository.

Notes after a blind code review (the pre-registered text and the run were not changed):

- The evaluation entry point enforces the sanity floor, the alignment check and the leakage audit. It does not itself run the planted-defect check or the independent audit; those were run by hand before the evaluation (see above). A future version should make them gates.
- The two CFTR identifiers without all eight values had no complete row at all, so the row-level rule and the identifier-level rule gave the same 74 units here. The code applies the rule per row, which would differ only for an identifier with a mix of complete and incomplete rows; none exists in this workbook (counts only, no values read for the check).
- Rows failing an alignment check are removed before the test (1 of 5,837 measured rows). done.md fixed only the 1% abort level.
- The Untreated comparisons use the units that have an Untreated value; their unit count is in the run summary, not in this file.

