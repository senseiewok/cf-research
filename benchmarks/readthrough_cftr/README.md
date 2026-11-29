# readthrough_cftr

A pre-registered test of one question: does a ridge model of extended stop-codon sequence context, trained only on non-CFTR rows of Supplementary Table 3 of Toledano, Supek and Lehner 2024 (DOI `10.1038/s41588-024-01878-5`), rank the 76 CFTR nonsense variants by reporter-assay readthrough better than stop identity plus the +4 nucleotide? The design, the refutation rule and the limits are in [`done.md`](done.md), which is committed before any CFTR readthrough value is read.

This is a reporter-cell ranking test. It says nothing about airway cells, patients or treatment, and it is not medical advice. With 76 identifiers it can only detect a Spearman gain of roughly 0.2 or larger (estimate), so "inconclusive" is the likeliest honest outcome.

## Files

| File | What it is |
| :--- | :--- |
| `done.md` | The pre-registration. |
| `readthrough_cftr.py` | Standard-library pipeline: xlsx reader, cleaning, alignment check, features, ridge, grouped CV, Spearman, bootstrap, leakage audit, `evaluate`. Cannot read CFTR values; its command line prints counts only. |
| `run_evaluation.py` | The only code that loads CFTR readthrough values. Tested on synthetic workbooks only until the lead runs it once. Writes a summary JSON of derived numbers. |
| `independent_audit.py` | Separate re-implementation (exact-fraction ridge and Spearman, bootstrap) with no shared imports. |
| `test_readthrough_cftr.py` | Unit tests on synthetic fixtures, planted defects and a synthetic end-to-end run. |

## How to run

From the repository root (Python 3.10+, standard library only):

```
python -m unittest discover -s benchmarks/readthrough_cftr -v
python benchmarks/readthrough_cftr/independent_audit.py --check
python benchmarks/readthrough_cftr/readthrough_cftr.py align --workbook <xlsx>
python benchmarks/readthrough_cftr/readthrough_cftr.py audit --workbook <xlsx>
python benchmarks/readthrough_cftr/readthrough_cftr.py floor --workbook <xlsx>   # training rows only
python benchmarks/readthrough_cftr/run_evaluation.py --workbook <xlsx> --out <summary.json> --confirm-done-md-committed
```

## Limits

Reporter cells, not airway. CFTR is about 1.4% of rows. The published CF-specific readthrough model is not run. The supplementary file's licence has no line of its own on the article page (the article is CC BY 4.0), so the workbook is not redistributed here and only derived summary numbers may be published, never per-variant values.
