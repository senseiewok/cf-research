# Reader packet: please check ten records (about 20 minutes)

For one person outside the lab, such as a geneticist, a genetic counselor or someone who works with variant data. We are not asking you to endorse anything. We are asking you to look for what we got wrong. Everything here is a draft (evidence tier T0) and **nothing is a result until you or someone like you has read it**.

## What we did, in three sentences
We took 1491 ClinVar records for CFTR that ClinVar classes as pathogenic or likely pathogenic, and sorted each into one of three groups by a written rule (below), using only the record's own notation and ClinVar's consequence labels. We then looked at how much each group weighs in the gnomAD v4.1.2 population database. One record dominated that weight, so a limit we set in advance (15% of the weight in unclassified records) was exceeded, and we did not interpret the weights.

## What we are not claiming
Nothing about people with cystic fibrosis, how many people carry any group, who can or cannot take a medicine, or what a group means for treatment. ClinVar counts show what laboratories submitted. gnomAD is mostly people not selected for CF.

## The rule in plain words (the full text is `done.md`)
- **Group A, predicted to make no protein:** a stop-gaining or frameshift change that is not in the last exon or the last 50 bases before the last exon junction; a change to the two bases at either end of an intron; a deletion of whole exons that is not a multiple of three bases.
- **Group B, overlap:** the same kinds of change when they are in the last exon or the last 50 bases before it; changes just inside an intron (3 to 8 bases); start-loss or stop-loss; in-frame whole-exon deletions.
- **Group C, makes protein by consequence:** missense, synonymous and in-frame small insertions or deletions (this includes F508del).
- **Unclassified:** anything else, shown with the reason.

## The table you are being asked to check
| Group | ClinVar records (all P/LP) | Share |
|-|-|-|
| A, no protein | 1056 | 70.8% |
| B, overlap | 77 | 5.2% |
| C, makes protein | 294 | 19.7% |
| Unclassified | 64 | 4.3% |

## Ten records to check
These are the ten that carry the most gnomAD weight once F508del is set aside (F508del is record 7105). Please open each ClinVar page and tell us whether our group fits the rule above.

| # | ClinVar record | Our group | gnomAD allele frequency (count of alleles) |
|-|-|-|-|
| 1 | [c.1210-12T\[5\]](https://www.ncbi.nlm.nih.gov/clinvar/variation/242535/) | unclassified (could not be classed by the rules) | 0.02927 (45303 of 1547804) |
| 2 | [c.350G>A (p.Arg117His)](https://www.ncbi.nlm.nih.gov/clinvar/variation/7109/) | C (makes protein by consequence) | 0.00214 (3445 of 1613574) |
| 3 | [c.1652G>A (p.Gly551Asp)](https://www.ncbi.nlm.nih.gov/clinvar/variation/7120/) | C (makes protein by consequence) | 0.00039 (631 of 1609586) |
| 4 | [c.1624G>T (p.Gly542Ter)](https://www.ncbi.nlm.nih.gov/clinvar/variation/7115/) | A (predicted to make no protein) | 0.00036 (585 of 1612120) |
| 5 | [c.3846G>A (p.Trp1282Ter)](https://www.ncbi.nlm.nih.gov/clinvar/variation/7129/) | A (predicted to make no protein) | 0.00026 (421 of 1613376) |
| 6 | [c.489+1G>T](https://www.ncbi.nlm.nih.gov/clinvar/variation/38799/) | A (predicted to make no protein) | 0.00019 (313 of 1606712) |
| 7 | [c.3528del (p.Lys1177fs)](https://www.ncbi.nlm.nih.gov/clinvar/variation/35868/) | A (predicted to make no protein) | 0.00017 (276 of 1613238) |
| 8 | [c.3909C>G (p.Asn1303Lys)](https://www.ncbi.nlm.nih.gov/clinvar/variation/7136/) | C (makes protein by consequence) | 0.00016 (252 of 1598060) |
| 9 | [c.1585-1G>A](https://www.ncbi.nlm.nih.gov/clinvar/variation/7112/) | A (predicted to make no protein) | 0.00014 (224 of 1586158) |
| 10 | [c.262_263del (p.Leu88fs)](https://www.ncbi.nlm.nih.gov/clinvar/variation/7232/) | A (predicted to make no protein) | 0.00012 (193 of 1579474) |

The first record carries 82% of the weight in the table with F508del removed. We have a web snippet, which we have not checked, that says ClinVar lists it as a pathogenic susceptibility variant with variable penetrance.

## Questions
1. Is a susceptibility allele such as the poly-T tract variant meaningful in a table that asks about 'makes no protein' versus 'makes protein'?
2. Is our rule for where a stop-gaining or frameshift change escapes decay (last exon, or within 50 bases of the last junction) a fair rule for CFTR?
3. Do any of the ten records belong in a different group, and why?
4. Is there a standard field or tool we should have used instead of writing this rule?
5. Is anything in this packet misleading, over-claimed, or likely to be misread?

## How to reply
This section is filled in by the lab's maintainer, who chooses and contacts the reader and records where your reply lives. The lab's agents do not contact anyone.

## Where this came from
ClinVar records fetched on 2026-11-29 (2322 records); gnomAD v4.1.2 export, file SHA-256 e657edd598a2cfd6...; scripts and the full history, including three earlier runs that had defects, are in `benchmarks/gap_map_classifier/` (`RESULTS.md`, `done.md`, `failures.jsonl`).
