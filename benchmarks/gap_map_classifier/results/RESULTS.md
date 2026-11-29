# Band classifier results (2026-11-29)

**What these are:** counts of ClinVar CFTR variation records classified pathogenic or likely pathogenic (P/LP), sorted into predicted protein-outcome bands by a fixed rule (`../done.md`). They are counts of **records (variants)**. They are not people, not cases, not allele frequency, and not how common any variant is. ClinVar counts reflect what laboratories submitted, and truncating variants are far easier to call pathogenic than missense variants, so the split below reflects classification practice, not disease burden. Evidence tier T0 until a person outside the lab reads it. Nothing here is a result.

## Two looks (both reported)
- **Run 1 (look 1)**, frozen inclusion rule: 1,154 records, A 816, B 37, C 293, unclassified 8. **Defective inclusion**: it dropped records titled under `NM_000492.3`, including F508del, and records with an empty `cdna_change`. Not a usable table. Kept in `results_run1_v1_inclusion.json`.
- **Run 2 (look 2)**, inclusion corrected under Addendum 1 (written before the run; same bands, terms and controls): below.

## Run 2: ClinVar CFTR P/LP records, 2026-11-29 fetch (2,322 records fetched)
| | All P/LP | "criteria provided" only |
|-|-|-|
| Band A, predicted no protein | 1,028 | 809 |
| Band B, overlap (uncertain) | 71 | 55 |
| Band C, makes protein by consequence | 294 | 195 |
| Unclassified | 98 | 72 |
| Total | 1,491 | 1,131 |

Unclassified, all P/LP: 59 unparsable `c.` changes (complex or unusual notation), 21 "intron variant" outside the +/-3 to +/-8 window, 11 with no consequence term, 7 with terms in two bands. Unclassified is 6.6% of records.
Excluded before banding: 285 conflicting classifications, 280 uncertain significance, 170 with no `c.` change on a CFTR transcript, 33 microsatellite and 13 haplotype records, and 37 other classification labels.
Records inside the last-junction window (c.4193 onward, where the rule is least certain): 40; positions are listed in the JSON.

## Checks
- Controls (19 triples, a planted defect that must fail, a synthetic table, transcript parity) passed before counts were printed.
- Independent codon check: for 580 single-nucleotide changes with a protein position in the title, ceil(c/3) matched the protein position in all 580 (0 mismatches). This supports using NM_000492.3 titles under the NM_000492.4 coordinates.
- Control alleles found in ClinVar: W1282X, G542X, R553X in A; G551D and F508del in C. I507del is not in the P/LP set.
- Transcript versions among included records: NM_000492.4 1,440; NM_000492.3 51.

## Not done / not claimed
- Mass comparison: **could_not_test** (no gnomAD extract; `gnomad` is manual access).
- No prediction row. No claim about people, eligibility, treatment, or what a band means for response. The "Pathogenic; drug response" records (17) were excluded by the frozen classification rule and are not counted in either run.
- Not yet: a person's read, a cross-family review of the code, a check of the 40 window positions and of the 59 unparsable notations by hand.
