# Band classifier results (2026-11-29)

**What these are:** counts of ClinVar CFTR variation records classified pathogenic or likely pathogenic (P/LP), sorted into predicted protein-outcome bands by a fixed rule (`../done.md` and its addenda). They are counts of **records (variants)**: not people, not cases, not allele frequency, not how common any variant is. ClinVar reflects what laboratories submitted and how it was classified, so the split is not a measure of disease burden. Evidence tier T0 until a person outside the lab reads it. These tables are not a result.

## Finding, in plain words (T0; not read by a person outside the lab)
- These are counts of ClinVar **records**, not people: they say what laboratories submitted, not how common any variant is, and they do not say that most people with CF carry a variant that makes no protein. Of the 1491 ClinVar CFTR records that were classed pathogenic or likely pathogenic and included by the rules (2322 fetched; the rest were excluded, see below), the rules sort 71% into Band A (predicted no protein), 5% into Band B (overlap, uncertain), 20% into Band C (makes protein by consequence) and could not class 4%. Records that ClinVar types as Microsatellite (for example I507del, written as a repeat) are excluded, so Bands A and C leave out a known class of pathogenic records.
- Weighted by gnomAD allele frequency (gnomAD v4.1.2, mostly people not selected for CF), one record, c.1210-12T[5] (band unclassified, AF 0.029), carries 81.5% of the F508del-removed mass (the whole unclassified group carries 81.8%). In our fetch it is an ordinary Pathogenic/Likely pathogenic record whose notation the rules could not parse. A web snippet we have **not checked** describes it as the 5T poly-T tract variant, listed by ClinVar as a pathogenic susceptibility variant with variable penetrance. The pre-registered 15% cap on unclassified mass was therefore exceeded, and by the rule the mass shares are reported, **not interpreted**.
- What this means: this approach cannot give a people-level figure. That needs genotype counts from people with CF (for example CFTR2 or a registry), which the lab may read and cite but, per the `cftr2` catalog entry (terms read 2026-10-05), may not copy or re-host without written permission; asking is a decision for the maintainer.
- A fifth look (a separate group for variable-penetrance records) was considered and **not run**: written after seeing why the fourth look failed, it would look like a result and carry no people-level meaning. The option is recorded in `done.md` (Addendum 4).
- Not yet: a reader outside the lab (see `READER_PACKET.md`), a review by a non-Anthropic model family, and a check of the unchecked T0 statements.

## Run 3: ClinVar CFTR P/LP records, fetched 2026-11-29 (2322 records fetched)
| | All P/LP | Assertion criteria provided or expert-reviewed |
|-|-|-|
| Band A, predicted no protein | 1056 | 1033 |
| Band B, overlap (uncertain) | 77 | 74 |
| Band C, makes protein by consequence | 294 | 268 |
| Unclassified | 64 | 61 |
| Total | 1491 | 1436 |

Unclassified, all P/LP: 64 records in all (4.3% of included records), of which: unparsable c. change 26; no mapped term: intron variant 21; no mapped term: none 11; multi-term 6.
Excluded before banding (831): classification not P/LP: Conflicting classifications of pathogenicity 285; classification not P/LP: Uncertain significance 280; no c. change on an NM_000492 transcript 170; object type: Microsatellite 33; classification not P/LP: Pathogenic; drug response 17; object type: Haplotype 13; classification not P/LP: drug response 10; classification not P/LP: Benign/Likely benign 10; classification not P/LP: Likely benign 4; classification not P/LP: Benign 4; classification not P/LP: not provided 2; classification not P/LP: Pathogenic/Likely pathogenic; other 1; object type: Variation 1; classification not P/LP:  1.
Whole-exon deletion rule banded 50 records. Records in the last-junction window (c.4193 onward, where the position rule is least certain): 40.

## Checks
- Controls, a planted defect that must fail, a synthetic table, inclusion-mode tests and transcript parity: passed (the run refuses to print counts otherwise).
- Transcript-coordinate check on canonical splice changes, by transcript version in the ClinVar title: NM_000492.4 tested 161, mismatches 0. Unreliable flag (over 1% mismatches) by version: {'NM_000492.4': False}. Versions in the included records: {'NM_000492.3': 51, 'NM_000492.4': 1440}. Versions with no tested record are **not verified**: ['NM_000492.3'].
- Review statuses among the 1491 included records: {'criteria provided, single submitter': 638, 'criteria provided, multiple submitters, no conflicts': 438, 'reviewed by expert panel': 338, 'no assertion criteria provided': 55, 'practice guideline': 22}.
- Remaining unparsable notations (26), by pattern: {'c.N-?_N+?del': 5, 'c.(N+N_N-N)_(N+N_N-N)dup': 4, 'c.(?_-N)_(*N_?)del': 3, 'c.(N+N_N-N)_(*N_?)del': 2, 'c.N-?_N+?dup': 2, 'c.(N+N_N-N)_(N)del': 2, 'c.-NA=': 1, 'c.(?_N)_(N+N_N-N)del': 1, 'c.(N+N_N-N)_(N+N_N-N)del(N+N_N-N)_(N+N_N-N)del': 1, 'c.N-NT[N]': 1, 'c.NC>R': 1, 'c.(N+N_N-N)_(N_+N_N-N)del(N+N_N-N)_(N+N_N-N)del': 1, 'c.(N)_(N+N_N-N)del': 1, 'c.(N+N_N-N)_(N+N_N-N)delinsN': 1}. Records containing `delins`: 60.
- Excluded by object type: Microsatellite records (repeat notation, for example `c.1516ATC[1]`, which is how ClinVar writes I507del) by classification: {'Pathogenic': 25, 'Pathogenic/Likely pathogenic': 5, 'Likely pathogenic': 3, 'Benign/Likely benign': 1, 'Uncertain significance': 1, 'not provided': 1, 'Conflicting classifications of pathogenicity': 1}. Some are real in-frame or frameshift changes, so bands A and C leave out a known class of P/LP records; this follows the frozen inclusion rule.
- Named alleles: W1282X: included, band A (NM_000492.4(CFTR):c.3846G>A (p.Trp1282Ter)); G542X: included, band A (NM_000492.4(CFTR):c.1624G>T (p.Gly542Ter)); R553X: included, band A (NM_000492.4(CFTR):c.1657C>T (p.Arg553Ter)); G551D: included, band C (NM_000492.4(CFTR):c.1652G>A (p.Gly551Asp)); F508del: included, band C (NM_000492.3(CFTR):c.1521_1523del (p.Phe508del)); I507del: in the fetch but not included (NM_000492.4(CFTR):c.1516ATC[1] (p.Ile507del); Pathogenic; Microsatellite).


## gnomAD mass comparison (look 4, Addendum 3 and 3b; gnomAD v4.1.2 export, 5883 rows, file SHA-256 e657edd598a2cfd6...)
Allele-frequency mass of the included ClinVar P/LP records, by band. Population allele frequency, **not people with CF** and not carriers of CF risk. Band C mass includes alleles with variable penetrance, and gnomAD is mostly people not selected for CF and is European-heavy; this table cannot be compared with registry genotype shares or eligibility figures, and is not people with CF.

| Band | Count share, F508del removed (1490 records) | Mass share, F508del removed | Count share, F508del included (1491) | Mass share, F508del included |
|-|-|-|-|-|
| A, predicted no protein | 70.9% | 6.8% | 70.8% | 5.1% |
| B, overlap | 5.2% | 0.5% | 5.2% | 0.4% |
| C, makes protein by consequence | 19.7% | 10.9% | 19.7% | 33.1% |
| Unclassified | 4.3% | 81.8% | 4.3% | 61.4% |

**The unclassified-mass cap is EXCEEDED** (unclassified mass share 81.8% of variants passing the joint filter, cap 15%): by the pre-registered rule the shares are reported and **not interpreted**.
Scope: the cap and the coverage figure refer to variants inside the export window that pass the joint filter. Records excluded by the frozen object-type rule (those ClinVar types as Microsatellite, for example I507del) are on neither side of the table. The c.1210-12T[5] record is **included** (ClinVar classification on the fetched record: Pathogenic/Likely pathogenic) and is unclassified by the rules.
Largest mass contributors (F508del removed): unclassified c.1210-12T[5] AF 0.02927 (AC 45303 of AN 1547804); C c.350G>A (p.Arg117His) AF 0.00214 (AC 3445 of AN 1613574); C c.1652G>A (p.Gly551Asp) AF 0.00039 (AC 631 of AN 1609586); A c.1624G>T (p.Gly542Ter) AF 0.00036 (AC 585 of AN 1612120); A c.3846G>A (p.Trp1282Ter) AF 0.00026 (AC 421 of AN 1613376); A c.489+1G>T AF 0.00019 (AC 313 of AN 1606712); A c.3528del (p.Lys1177fs) AF 0.00017 (AC 276 of AN 1613238); C c.3909C>G (p.Asn1303Lys) AF 0.00016 (AC 252 of AN 1598060); A c.1585-1G>A AF 0.00014 (AC 224 of AN 1586158); A c.262_263del (p.Leu88fs) AF 0.00012 (AC 193 of AN 1579474).
D (count share minus mass share, Band A, F508del removed) = 64.1 points; leave-one-out for the top 5: {'242535': 34.2, '7109': 63.7, '7120': 64.0, '7115': 65.0, '7129': 64.7}; with the top k removed (k=1,3,5): {'1': 34.2, '3': 11.7, '5': 18.9}. Carried by named alleles (does removing any one of 1490 records alone move D below 15?): no; the smallest D after one removal is 34.2. Removing the top 3 together does move D below 15 (see the k values above).
Reading rule (top 5 plus F508del removed from both sides, n=1485): Band A count share 71.0%, mass share 52.0%, gap 18.9 points. No verdict (not interpreted: unclassified-mass cap exceeded).
Sampling error in gnomAD counts only (Poisson resample of allele counts, count share fixed; not a confidence interval): D 63.9 to 64.3.
Join: 433 of 433 gnomAD rows tagged P/LP by gnomAD matched a fetched record (100.0%); 425 of 1491 included records have a gnomAD row. Records without a gnomAD row: {'outside_export_window': 35, 'inside_window_absent': 1031, 'allele_count_zero': 0}. gnomAD's ClinVar tags are a snapshot from an earlier ClinVar release than the 2026-11-29 fetch.
Coverage (variants passing the joint filter): mass of included records 0.04784; mass of gnomAD P/LP-tagged records outside the included set 0.00023. Rows joined with Allele Number under half the maximum: 0 (summed AF 0.00000). Joined rows not passing the joint filter: 1. Largest gap between the exported Allele Frequency and AC/AN: 0.00e+00.
Per-ancestry shares (groups with fewer than 20 included alleles are suppressed), F508del removed and included, are in the JSON.

## The looks, all kept
- **Run 1** (frozen inclusion rule): 1154 records. Defective inclusion (dropped records titled under NM_000492.3, including F508del, and records with an empty `cdna_change`). Not a usable table.
- **Run 2** (inclusion corrected, Addendum 1): 1491 records. Superseded: it still had the defects listed in Addendum 2 (a substring-matched review column, `delins` read as `del`, uncertain-endpoint deletions unparsed, a whole-exon rule order that differed from `done.md`).
- **Run 3** (look 3, Addendum 2, written before the run): the table above.
- **Look 4** (Addendum 3 and 3b, written before any frequency was read): the gnomAD mass comparison above; its code was re-emitted twice after blind reviews, with old and new values in `failures.jsonl`.

## Known gaps, not fixed (each would change counts and so needs a new, labelled look; recorded in `failures.jsonl`)
- The whole-exon rule needs both range ends intronic; a deletion that ends in the 5' or 3' UTR is not banded by notation.
- The intron rule reads only the start offset of a range.
- `whole_exon_deletion` does not check that an intronic offset sits on an exon boundary, and the tests use `c.53-100` style anchors that are not valid HGVS.
- The terms rule ignores unmapped terms when another band applies (done.md rule 5 is last in the order).

## Not done / not claimed
- Mass comparison: ran once as look 4; see the section above.
- No prediction row. Nothing about people, eligibility, treatment, or what a band means for response.
- Not yet: a person's read; a review by a non-Anthropic model family (a local gemma4 attempt hit its output-token limit and produced nothing; two rounds were done by one Opus-family seat); a hand check of the window positions and of the remaining unparsable notations; a check of NM_000492.3 numbering on records that can test it.
