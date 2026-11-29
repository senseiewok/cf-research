# done.md: ClinVar-only band classifier for CFTR pathogenic variants

Written 2026-11-29, before any band count exists. Evidence tier T0 until a person outside the lab reads it. Council: two Sonnet 5.5 seats on the draft plus two decision seats (record in `.lab-files/scratch/2026-11-29-council-decision-record.md`, not committed). No prediction row is opened: this is a tool and a table.

## Question
How is the set of ClinVar CFTR variants classified pathogenic or likely pathogenic (P/LP) split by predicted protein outcome? Counts of ClinVar variation records only. Not people, not cases, not allele frequency, not eligibility, not treatment. ClinVar counts reflect what laboratories submitted, not how often a variant occurs.

## Sources and pins
- `clinvar` (admitted API, `sources/catalog.yaml`): esearch for the P/LP list, esummary for record fields. One request per 1.2 seconds or slower; client name sent is a generic tool name; no keys.
- Transcript: RefSeq `NM_000492.4` (MANE Select; fetched once as GenBank text from NCBI nuccore). 27 exons, CDS at transcript positions 71 to 4513, so c.1 is transcript position 71. Exon cDNA coordinates are computed by the code from the fetched record, not typed.
- The manifest records at fetch time: ClinVar fetch date, the number of UIDs, the SHA-256 of the sorted UID list, the SHA-256 of the transcript text, the script SHA-256. Fetching writes only raw files to a git-ignored folder; no count by band is produced until the classifier runs.
- Not pinned from ClinVar: a release number (the esummary does not state one); the fetch date stands in for it.

## Inclusion
Records returned by `CFTR[gene] AND ("pathogenic"[clinsig] OR "likely pathogenic"[clinsig])`. Kept only if `germline_classification.description` is exactly "Pathogenic", "Likely pathogenic" or "Pathogenic/Likely pathogenic", the record has a parsable `c.` change on NM_000492.4 in its title, and `obj_type` is a small variant or deletion/insertion/duplication/indel. Everything else is counted as excluded with its reason (conflicting, other classification, no c. change, structural type). The review-status filter is **not** applied as a gate; instead the table is shown for all P/LP and again for records with "criteria provided" in the review status, so the reader sees the effect.

## Bands (frozen; applied by code; ordered rules, first match wins)
Position uses the c. coordinate of the variant start. `W` = the last-junction window: c.4193 to c.4242 (50 nt upstream of the last exon-exon junction) and everything from c.4243 (last exon) onward.

1. If the ClinVar consequence list contains terms that map to more than one band, the record is **unclassified: multi-term** (never resolved by a person).
2. **Band A, predicted no protein:**
   - consequence "nonsense" or "frameshift variant" with start position before c.4193;
   - consequence "splice donor variant" or "splice acceptor variant";
   - a deletion whose both ends fall at or beyond exon boundaries and that removes whole exons with a deleted coding length not divisible by 3.
3. **Band B, overlap (uncertain):**
   - "nonsense" or "frameshift variant" with start position at or after c.4193 (a proxy: the frameshift's new stop is not located);
   - "initiator codon variant" or "stop lost";
   - "intron variant" with a c. intronic offset from +3 to +8 or from -8 to -3 (possible splice effect, not shown here);
   - a whole-exon deletion with deleted coding length divisible by 3.
4. **Band C, makes protein by consequence:** "missense variant", "synonymous variant", "inframe deletion", "inframe insertion", "inframe indel", "inframe duplication" (this includes F508del).
5. **Unclassified**, reported with the term or reason and the count: every other consequence term (UTR, deep intronic offsets, others), unknown terms, unparsable positions, multi-term records. No band is assigned by a person or model.
Term matching is by lower-case text with underscores and spaces treated as equal.

## Quantities the tool prints
Counts per band, for all P/LP and for "criteria provided" only; unclassified counts by term or reason; exclusion counts by reason; the number of records whose position is inside the last-junction window (where the rule is least certain), listed by position; every figure labelled "variants" or "records".

## Success test
A script run produces one JSON file and one Markdown table with the quantities above, and every control below passes before the counts are printed.

## Positive controls (each triple must land in the stated band, or the run stops)
A table of (title, consequence list, object type) with expected band, held in the test file:
- W1282X c.3846G>A nonsense, G542X c.1624G>T, R553X c.1657C>T: A.
- Nonsense at c.4192 (just outside the window): A. At c.4193 and c.4300: B.
- Canonical splice c.621+1G>T and c.1585-1G>A: A. Intron variant c.2657+5G>A: B. Deep intronic c.3849+4000C>T: unclassified.
- F508del c.1521_1523del (inframe deletion), I507del c.1519_1521del, G551D c.1652G>A missense: C.
- A record with consequence terms in two bands: unclassified, multi-term.
- A planted defect (`--planted-defect` flag moves one control's expected band): the test must fail with non-zero exit.
- A synthetic table with known per-band counts must be reproduced exactly.
- Transcript parity: the code must find 27 exons, CDS 71..4513, last-junction c.4242/c.4243; any mismatch stops the run.
Facts in this section about specific alleles were named from memory by reviewers; the transcript check and a ClinVar lookup of each named allele (the tool reports the ClinVar title for each it finds) are part of the run, and a mismatch is reported, not fixed silently.

## Stopping rule
One run for the result, `look_count` 1. Rules, positions, the window and the filter above do not change after counts are seen. A rerun after a code fix is a failure-log line, not a new result. A second analysis is a new task. Throttling: if NCBI returns an error or rate-limit response, wait and retry at most 3 times with doubling pauses, then stop and report.

## Not claimed
People with CF, cases, how common any variant is, eligibility, treatment or prices, which band can or cannot be treated, that a band predicts response, or that these counts say anything about allele frequency. A "mass comparison" with gnomAD: `could_not_test` (no extract supplied; `gnomad` is manual access).

## Failure log
`failures.jsonl` in this folder, one line per attempt that did not work.

## Addendum 1 (2026-11-29, written after run 1 and before run 2; the original text above is unchanged)
Run 1 (look 1) used the frozen inclusion rule and produced a table with a known inclusion defect (see `failures.jsonl`): records titled under `NM_000492.3`, and records with an empty `cdna_change`, were excluded, including F508del. Run 1 is kept at `results/results_run1_v1_inclusion.json`, labelled "defective inclusion; not a usable table".
Run 2 (look 2) changes **only the inclusion step**: accept any `NM_000492.` version in the title; take the c. change from `variation_set[0].cdna_change`, and if that is empty, from the title (`:c.` up to the first space). Bands, terms, window, classes, positions and controls are unchanged. Transcript caveat: c. numbering of NM_000492.3 is assumed equal to NM_000492.4 (same CDS); this is checked, not assumed, by an independent test: for every included single-nucleotide change inside the CDS with a protein position in the title, the codon number ceil(c/3) must equal that protein position, and the mismatch count is reported. If mismatches exceed 1% of tested records, run 2 is reported as unreliable. Both runs are reported; run 2 is look 2 and is not described as a first look. The change was decided from the cause of the defect, not from any band count.

## Addendum 2 (2026-11-29, written after a blind review of run 2 and before run 3; the text above is unchanged)
A blind review (Opus-family seat) of the PR diff found defects, each verified against the code or the data (`failures.jsonl`). Run 3 (look 3) applies these changes and nothing else; both earlier runs are kept and labelled.
1. **Review column:** the second table column is now "assertion criteria provided or expert-reviewed", an explicit allow-list: criteria provided single submitter, criteria provided multiple submitters no conflicts, reviewed by expert panel, practice guideline. ("no assertion criteria provided" is no longer counted.)
2. **Rule order made literal to this file:** multi-term check on terms; then band A if any A rule (terms or whole-exon notation) applies, else B, else C, else unclassified. A splice term (A) therefore wins over an in-frame whole-exon deletion (B). "inframe variant" is removed from rule 4's list (it was never frozen).
3. **Parsing:** `delins` is no longer read as `del`. Uncertain-endpoint deletions of the form `c.(a_b)_(c_d)del` are parsed using the certain stretch (from b to c); forms with `?` stay unparsable. A start in the 5' UTR gives no position-rule band; a start in the 3' UTR counts as past the last junction (B for nonsense or frameshift terms). The window list includes 3' UTR starts.
4. **Checks:** a real transcript-coordinate test (canonical splice SNVs: the c. base must be the last base of an exon for +1/+2, or the first for -1/-2, in NM_000492.4), reported per transcript version in the title, with an unreliability flag above 1% mismatches. The codon check is kept only as a same-transcript parsing check and is not cited as supporting version equivalence. The run refuses to print counts unless the planted defect fails.
5. **Controls:** the splice control `c.621+1G>T` (legacy numbering, cited from memory) becomes `c.489+1G>T`; new tests cover inclusion modes, the allow-list, the tally function, the delins and uncertain-range parsing, and the boundary check with a planted off-by-one.
6. **Named alleles:** the report lists each named allele both among included rows and among any record in the fetch (with its classification and object type), so "not in the set" is never written without that lookup.
7. **Report text** is generated from the JSON by `write_report.py`, not typed.
Inclusion for run 3 is the Addendum 1 rule (v2). The Addendum 1 sentence "changes only the inclusion step" understated it: that run also took the c. change from the title when `cdna_change` was empty, which exposed 58 additional unparsable notations.

## Addendum 3 (2026-11-29): mass comparison with a person-supplied gnomAD extract. Written before any gnomAD frequency was read; only the file header, the row count (5,883) and one first row (c.-71_-70del) were seen.
The file is `gnomAD_v4.1.2_ENSG00000001626_2026_11_29_08_53_58.csv`, exported by the maintainer's request from the gnomAD browser (release v4.1.2, default filters, exomes and genomes, filtered variants not shown); kept outside the repos; its SHA-256 is recorded by the script and is not committed. gnomAD primary data are CC0 per the catalog; this run credits gnomAD v4.1.2. The ClinVar bands are those of run 3 (Addendum 2 rules, v2 inclusion); nothing in the bands changes.

**Join.** Each included ClinVar record is joined to a gnomAD row by the gnomAD column "ClinVar Variation ID" equal to the ClinVar record's `uid`. Integrity check before any mass is computed: of gnomAD rows with a non-blank ClinVar ID, at least 90% must match a fetched record uid; otherwise the run stops and reports (no fallback join is allowed after the fact). A band-A, B, C or unclassified record with no gnomAD row has zero mass and is counted as "not in gnomAD".

**Mass.** Per joined record, the gnomAD overall `Allele Frequency` (joint exomes and genomes as exported). Band mass = sum of that over the band's records. Mass share = band mass over the sum across A, B, C and unclassified. Also reported: per-ancestry shares (allele count over allele number per group, for each group in the file), the same tables with F508del removed (**primary**) and included, how many included records are absent from gnomAD, and "coverage": the mass (by gnomAD's own ClinVar column) of variants labelled pathogenic or likely pathogenic that are outside our included set, so a reader sees what the included set leaves out.

**Pre-stated reading rule (chosen from the ClinVar count shares only: A 70.8%, B 5.2%, C 19.7%, unclassified 4.3% of 1,491 included records).** Quantity D = Band A count share (70.8%) minus Band A mass share, F508del removed, overall. Reading: if D is at least 15 percentage points, say "Band A is a much larger part of the variant list than of population allele mass" (as the larger-than-expected-by-count pattern); if D is below 15, say "no such gap at this threshold". D with a 95% bootstrap interval over included records (10,000 resamples, seed 20261129). It is a descriptive reading, not a ledger prediction: no prediction row is opened. The expected direction is not in doubt because common alleles dominate allele mass; the table is reported for its numbers, not as a finding.
**Caps and caveats printed with the table.** If unclassified mass exceeds 15% of total mass, say so and do not interpret the shares. ClinVar submissions and gnomAD carriers are two different sets of alleles (ClinVar records are what laboratories submitted; gnomAD is mostly people not selected for CF); mass here is population allele frequency, not people with CF and not a measure of how many people carry any band.

**Stopping rule.** One run (look 4 of the ClinVar set, the first read of gnomAD mass). The rule, threshold, join, versions and seed above are not changed after the numbers are seen. A defect found afterwards is recorded in `failures.jsonl`; a corrected rerun is a new labelled look.

## Addendum 3b (2026-11-29): amends Addendum 3 after a blind review, still before any gnomAD frequency or classification value was read (only the header names were seen)
Supersedes Addendum 3 where they differ: the integrity check, the reading rule, the interval, and the zero-mass groups. The band rules, the join key and the stopping rule stand.

**Exact columns used** (from the file header): `ClinVar Variation ID`, `ClinVar Germline Classification`, `Allele Frequency` (the single joint column), `Allele Count`, `Allele Number`, `Filters - joint`, and for each ancestry group its `Allele Count <group>` and `Allele Number <group>`. The join is by uid equal to `ClinVar Variation ID` (the ClinVar uid is the numeric part of the VCV accession, checked on the fetched records).

**Integrity check (replaces the 90% rule).** Count only gnomAD rows whose own `ClinVar Germline Classification` is Pathogenic, Likely pathogenic or Pathogenic/Likely pathogenic. At least 90% of those must match a fetched uid or the run stops and reports. Also reported: how many included records have a gnomAD row. If an included uid matches more than one gnomAD row, the run stops (no sum, no first-row pick). gnomAD's ClinVar annotation is a snapshot from an earlier ClinVar release than the 2026-11-29 fetch; this is stated in the report, and drift in both directions is expected.

**Same record set.** F508del is the record with uid 7105 (c.1521_1523del). Primary comparison: F508del removed from both the count share (1,490 records) and the mass share. Records excluded by the frozen object-type rule (including the repeat-notation I507del and the 5T tract) are not in either side; the report says so.

**Zero-mass records are split into three groups**, by rule: outside the export window (c. position in an intron beyond 75 nt of an exon, or more than 75 nt into the 5' or 3' UTR, which the browser export does not show); inside the window but absent from the file; present with allele count 0. The 15% unclassified-mass cap and the "coverage" figure refer only to variants inside the export window that pass the joint filter, and the report says so.

**Concentration outputs (always printed).** Top 10 records by mass contribution with band, title, AF, AC and AN; D with each of the top 5 removed one at a time; D with the top k removed for k = 1, 3, 5; the number and summed AF of joined rows whose Allele Number is under 50% of the maximum in the file. Per-ancestry shares are printed only where the group's total allele count across included records is at least 20; otherwise "too few alleles".

**Reading rule (replaces the 15-point rule, which was close to certain by construction).** Let A_count be the Band A share of the included records after the top 5 mass contributors are removed from both sides, and A_mass the Band A share of mass after the same removal. If |A_count − A_mass| is at most 10 percentage points, the reading is "once the five most common alleles are set aside, the rarer variants have a band mix like the variant list"; if more than 10, "they do not". This can fail in either direction. Separately, if removing any single record moves the F508del-removed D across 15 points, the report says "carried by named alleles" and gives no reading. D (count share minus mass share, F508del removed, all P/LP column) is also printed as a number.

**Uncertainty (replaces the bootstrap over records).** A Poisson resample of each record's allele count given its Allele Number, 10,000 resamples, seed 20261129, labelled "sampling error in gnomAD counts only"; the count share is held fixed. It is not a confidence interval for the population.

**Caveat printed with the table.** "Band C mass includes alleles with variable penetrance, and gnomAD is mostly people not selected for CF and is European-heavy; this table cannot be compared with registry genotype shares or eligibility figures, and is not people with CF." The generated report replaces the stale "mass comparison could_not_test" line with the run's outcome (or the stop reason).

## Addendum 4 (2026-11-29): decision not to run a fifth look; the option is recorded
After the mass comparison (look 4) exceeded its pre-registered unclassified-mass cap because of one record (the poly-T tract variant, c.1210-12T[5]; ClinVar uid 242535), a two-seat agent council (see `COUNCIL_RECORD.md`) considered a fifth look that would report variable-penetrance or susceptibility records as their own group outside bands A, B and C. **Decision: it is not run.** A rule written after seeing why the fourth look failed would be the forking-paths pattern pre-registration exists to prevent, and gnomAD (mostly people not selected for CF) cannot answer a people-level question whatever the grouping. The decision was made by agents and is **not human-reviewed**.
The option is kept here so nobody has to rediscover it, and so any later look is labelled as the maintainer's choice, written before its run:
- Identification (band-blind, applied first): a record joins the group if ClinVar's germline classification text carries a susceptibility, low-penetrance or risk-factor qualifier, or its title matches a repeat-tract notation such as `c.1210-12T[n]` or `TG[n]`, or its uid is on a short allow-list written into the done file before the run (uid 242535 for 5T; R117H, uid 7109, only after a person confirms the label from ClinVar and CFTR2).
- Report for the group only: record count, gnomAD mass and its share of the joint total, each record listed with AF, AC and AN, and the cap computed with and without the group. The group is never folded into a band share, no reading rule applies to it, and the 15% cap wording stays as written.
- Why 5T would not simply go in Band C: Band C means "makes protein by consequence" by the record's own notation, and 5T is written in repeat notation with an intron-variant label; web snippets we have not checked describe it as common in the general population and as a susceptibility variant with variable penetrance, which would put a different kind of record into a share that reads as disease burden.
In the lab's fetch, record 242535 is classed Pathogenic/Likely pathogenic (multiple submitters, no conflicts), like any other included record. Every statement here about 5T's mechanism, penetrance, frequency (the snippets say about 3.6% in genomes; the gnomAD export used here shows about 0.029, an unexplained difference) and clinical associations is T0 from web snippets, unchecked against ClinVar 242535 and CFTR2.
**Errata and clarifications (added 2026-11-29, after reviews; the text above is unchanged):** (1) Addendum 3b said records excluded by the frozen object-type rule included "the 5T tract". That was wrong: the c.1210-12T[5] record (uid 242535) is included and unclassified because the rules could not parse its notation; only records ClinVar types as Microsatellite (33, including I507del) are excluded. (2) Addendum 3b's "top 5 mass contributors" removed from both sides was applied as F508del (record 7105) plus the top 5 of the remaining records, six in all (decided in code before the run, recorded in `failures.jsonl`). (3) The "Not claimed" line near the top of this file that says the gnomAD mass comparison is `could_not_test` is superseded by Addenda 3 and 3b and the look 4 result. (4) Record 242535 alone carries 81.5% of the F508del-removed mass; the whole unclassified group carries 81.8%. Earlier text that credited the single record with 81.8% was wrong. (5) A second ClinVar record for the same deletion as F508del (c.1522_1524del, uid 4072070, Band C) stays in the set when uid 7105 is removed; it has no gnomAD row, so it adds no mass.
