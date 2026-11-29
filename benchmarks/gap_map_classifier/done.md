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
