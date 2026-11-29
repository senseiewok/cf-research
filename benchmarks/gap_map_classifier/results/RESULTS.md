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
- Controls, a planted defect that must fail, a synthetic table, inclusion-mode tests and transcript parity: passed (the run refuses to print counts otherwise).
- Transcript-coordinate check on canonical splice changes, by transcript version in the ClinVar title: NM_000492.4 tested 161, mismatches 0. Unreliable flag (over 1% mismatches) by version: {'NM_000492.4': False}. Versions in the included records: {'NM_000492.3': 51, 'NM_000492.4': 1440}. Versions with no tested record are **not verified**: ['NM_000492.3'].
- Review statuses among the 1491 included records: {'criteria provided, single submitter': 638, 'criteria provided, multiple submitters, no conflicts': 438, 'reviewed by expert panel': 338, 'no assertion criteria provided': 55, 'practice guideline': 22}.
- Remaining unparsable notations (26), by pattern: {'c.N-?_N+?del': 5, 'c.(N+N_N-N)_(N+N_N-N)dup': 4, 'c.(?_-N)_(*N_?)del': 3, 'c.(N+N_N-N)_(*N_?)del': 2, 'c.N-?_N+?dup': 2, 'c.(N+N_N-N)_(N)del': 2, 'c.-NA=': 1, 'c.(?_N)_(N+N_N-N)del': 1, 'c.(N+N_N-N)_(N+N_N-N)del(N+N_N-N)_(N+N_N-N)del': 1, 'c.N-NT[N]': 1, 'c.NC>R': 1, 'c.(N+N_N-N)_(N_+N_N-N)del(N+N_N-N)_(N+N_N-N)del': 1, 'c.(N)_(N+N_N-N)del': 1, 'c.(N+N_N-N)_(N+N_N-N)delinsN': 1}. Records containing `delins`: 60.
- Excluded by object type: Microsatellite records (repeat notation, for example `c.1516ATC[1]`, which is how ClinVar writes I507del) by classification: {'Pathogenic': 25, 'Pathogenic/Likely pathogenic': 5, 'Likely pathogenic': 3, 'Benign/Likely benign': 1, 'Uncertain significance': 1, 'not provided': 1, 'Conflicting classifications of pathogenicity': 1}. Some are real in-frame or frameshift changes, so bands A and C leave out a known class of P/LP records; this follows the frozen inclusion rule.
- Named alleles: W1282X: included, band A (NM_000492.4(CFTR):c.3846G>A (p.Trp1282Ter)); G542X: included, band A (NM_000492.4(CFTR):c.1624G>T (p.Gly542Ter)); R553X: included, band A (NM_000492.4(CFTR):c.1657C>T (p.Arg553Ter)); G551D: included, band C (NM_000492.4(CFTR):c.1652G>A (p.Gly551Asp)); F508del: included, band C (NM_000492.3(CFTR):c.1521_1523del (p.Phe508del)); I507del: in the fetch but not included (NM_000492.4(CFTR):c.1516ATC[1] (p.Ile507del); Pathogenic; Microsatellite).

## Known gaps, not fixed (each would change counts and so needs a new, labelled look; recorded in `failures.jsonl`)
- The whole-exon rule needs both range ends intronic; a deletion that ends in the 5' or 3' UTR is not banded by notation.
- The intron rule reads only the start offset of a range.
- `whole_exon_deletion` does not check that an intronic offset sits on an exon boundary, and the tests use `c.53-100` style anchors that are not valid HGVS.
- The terms rule ignores unmapped terms when another band applies (done.md rule 5 is last in the order).

## Not done / not claimed
- Mass comparison: **could_not_test** (no gnomAD extract; `gnomad` is manual access).
- No prediction row. Nothing about people, eligibility, treatment, or what a band means for response.
- Not yet: a person's read; a review by a non-Anthropic model family (a local gemma4 attempt hit its output-token limit and produced nothing; two rounds were done by one Opus-family seat); a hand check of the window positions and of the remaining unparsable notations; a check of NM_000492.3 numbering on records that can test it.
