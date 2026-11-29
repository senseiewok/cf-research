# Band classifier results (2026-11-29)

**What these are:** counts of ClinVar CFTR variation records classified pathogenic or likely pathogenic (P/LP), sorted into predicted protein-outcome bands by a fixed rule (`../done.md` and its two addenda). They are counts of **records (variants)**: not people, not cases, not allele frequency, not how common any variant is. ClinVar reflects what laboratories submitted and how it was classified, so the split is not a measure of disease burden. Evidence tier T0 until a person outside the lab reads it. These tables are not a result.

## Three looks, all kept
- **Run 1** (frozen inclusion rule): 1154 records. Defective inclusion (dropped records titled under NM_000492.3, including F508del, and records with an empty `cdna_change`). Not a usable table.
- **Run 2** (inclusion corrected, Addendum 1): 1491 records. Superseded: it still had the defects listed in Addendum 2 (a substring-matched review column, `delins` read as `del`, uncertain-endpoint deletions unparsed, a whole-exon rule order that differed from `done.md`).
- **Run 3** (look 3, Addendum 2, written before the run): the table below.

## Run 3: ClinVar CFTR P/LP records, fetched 2026-11-29 (2322 records fetched)
| | All P/LP | Assertion criteria provided or expert-reviewed |
|-|-|-|
| Band A, predicted no protein | 1056 | 1033 |
| Band B, overlap (uncertain) | 77 | 74 |
| Band C, makes protein by consequence | 294 | 268 |
| Unclassified | 64 | 61 |
| Total | 1491 | 1436 |

Unclassified, all P/LP: unparsable c. change 26; no mapped term: intron variant 21; no mapped term: none 11; multi-term 6 (4.3% of included records).
Excluded before banding (831): classification not P/LP: Conflicting classifications of pathogenicity 285; classification not P/LP: Uncertain significance 280; no c. change on an NM_000492 transcript 170; object type: Microsatellite 33; classification not P/LP: Pathogenic; drug response 17; object type: Haplotype 13; classification not P/LP: drug response 10; classification not P/LP: Benign/Likely benign 10; classification not P/LP: Likely benign 4; classification not P/LP: Benign 4; classification not P/LP: not provided 2; classification not P/LP: Pathogenic/Likely pathogenic; other 1; object type: Variation 1; classification not P/LP:  1.
Whole-exon deletion rule banded 50 records. Records in the last-junction window (c.4193 onward, where the position rule is least certain): 40.

## Checks
- Controls, a planted defect that must fail, a synthetic table, inclusion-mode tests and transcript parity passed before counts were printed (the run refuses otherwise).
- Transcript-coordinate check on canonical splice changes, by transcript version in the ClinVar title: NM_000492.4 tested 161, mismatches 0. Records titled under NM_000492.3 (51 included) had no canonical splice SNVs to test, so equivalence of the two versions' numbering is **not verified**.
- Named alleles: W1282X: included, band A (NM_000492.4(CFTR):c.3846G>A (p.Trp1282Ter)); G542X: included, band A (NM_000492.4(CFTR):c.1624G>T (p.Gly542Ter)); R553X: included, band A (NM_000492.4(CFTR):c.1657C>T (p.Arg553Ter)); G551D: included, band C (NM_000492.4(CFTR):c.1652G>A (p.Gly551Asp)); F508del: included, band C (NM_000492.3(CFTR):c.1521_1523del (p.Phe508del)); I507del: in the fetch but not included (NM_000492.4(CFTR):c.1516ATC[1] (p.Ile507del); Pathogenic; Microsatellite).

## Not done / not claimed
- Mass comparison: **could_not_test** (no gnomAD extract; `gnomad` is manual access).
- No prediction row. Nothing about people, eligibility, treatment, or what a band means for response.
- Not yet: a person's read; a second-round review of the Addendum 2 code by a different model family; a hand check of the window positions and of the remaining unparsable notations; a check of NM_000492.3 numbering on records that can test it.
