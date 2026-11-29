# Reader packet: please check twenty-one records (about 30 minutes)

**Draft for the maintainer to approve or change before it is sent.** For one person outside the lab, such as a geneticist, a genetic counselor or someone who works with variant data. We are not asking you to endorse anything. We are asking you to look for what we got wrong. Everything here is a draft (evidence tier T0) and **nothing is a result until you or someone like you has read it**.

## What we did, in a few sentences
ClinVar returned 2322 CFTR records that at least one submitter classed as pathogenic or likely pathogenic. After a fixed set of exclusions (below), 1491 records could be sorted by a written rule into groups, using only each record's own notation and ClinVar's consequence labels. This is our third version of that table: the first two had defects that we found and fixed, and the history is kept in the repository. We then asked how much each group weighs in the gnomAD v4.1.2 population database. One record dominated that weight, so a limit we set in advance (15% of the weight in unclassified records) was exceeded, and we did not interpret the weights.

## What is not in the table
The 831 records left out are: classifications other than pathogenic or likely pathogenic on the fetched record (conflicting, uncertain, benign, drug response and a few others); 33 records ClinVar types as Microsatellite, which includes the repeat-notation I507del; 13 haplotype records; and 170 records with no c. change on an NM_000492 transcript. Groups A and C therefore leave out a known class of pathogenic records written in repeat notation.

## What we are not claiming
Nothing about people with cystic fibrosis, how many people carry any group, who can or cannot take a medicine, or what a group means for treatment. In particular, a percentage of ClinVar records is **not** a percentage of people. ClinVar shows what laboratories submitted. gnomAD is mostly people not selected for CF.

## The rule in plain words (the full text is `done.md`; 'stop-gaining' means the same as 'nonsense')
- **Group A, predicted to make no protein:** a stop-gaining or frameshift change that is not in the last exon or the last 50 bases before the last exon-exon junction; a change to the two bases at either end of an intron (these can also cause an in-frame exon skip, which we do not model); a deletion of whole exons that is not a multiple of three bases.
- **Group B, overlap (uncertain):** a stop-gaining or frameshift change that is in the last exon or the last 50 bases before the junction; a change 3 to 8 bases inside an intron when ClinVar labels it only 'intron variant' (we read the start of the change only); start-loss or stop-loss; a whole-exon deletion that is a multiple of three bases.
- **Group C, makes protein by consequence:** missense, synonymous (some of these act through splicing, which we do not model) and small in-frame insertions or deletions. This includes F508del; 'makes protein' here means a protein is made, not that it works.
- **Unclassified:** anything else, with the reason shown.
- Rule order when more than one applies: Group A first, then B, then C. Records whose consequence labels fall in two different groups are left unclassified.

## Known gaps in our rule (checking these is welcome)
A whole-exon deletion is recognised only when both ends of the range are written as intron positions; a range that ends in the 5' or 3' untranslated region is not. The 3 to 8 base intron rule reads only the start of a range. We do not check that an intron offset sits next to an exon boundary. 26 notations could not be parsed at all. For 51 records titled under the older transcript NM_000492.3 we have not verified that the numbering matches NM_000492.4.

## The table you are being asked to check (counts of ClinVar records, not people)
| Group | ClinVar records | Share of the 1491 |
|-|-|-|
| A, predicted no protein | 1056 | 70.8% |
| B, overlap (uncertain) | 77 | 5.2% |
| C, makes protein by consequence | 294 | 19.7% |
| Unclassified | 64 | 4.3% |

## Part 1: ten well-known records (not a representative sample)
These are the ten with the most gnomAD weight once F508del (record 7105) is set aside, so most are well-known alleles whose group a geneticist can confirm in seconds. Agreement on these says little about the harder parts of the rule; Part 2 is for those. Please open each ClinVar page and tell us whether our group fits the rule above.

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

The first record carries 82% of the weight in the table with F508del removed. It is in our table as an ordinary pathogenic or likely pathogenic record (ClinVar classification on the fetched record: Pathogenic/Likely pathogenic, multiple submitters, no conflicts; ClinVar consequence 'intron variant'; the rules could not classify it). A web snippet, which we have **not** checked, says ClinVar also describes it as a pathogenic susceptibility variant with variable penetrance. The gnomAD export shows an allele frequency of about 0.029; the snippet said about 3.6% in genomes, and we have not explained the difference.

## Part 2: edge cases, drawn by a seeded random sample (seed 20261129) from each part of the rule
These test the parts of the rule that Part 1 does not. Please tell us whether our group is right and whether the rule text, applied by hand, gives the same answer.

| # | Why it is here | ClinVar record | Our group, and why |
|-|-|-|-|
| 11 | in the last-exon window (the 50-base rule) | [c.4280T>C (p.Ile1427Thr)](https://www.ncbi.nlm.nih.gov/clinvar/variation/35886/) | C (makes protein by consequence); term |
| 12 | in the last-exon window (the 50-base rule) | [c.4312del (p.Arg1438fs)](https://www.ncbi.nlm.nih.gov/clinvar/variation/2507398/) | B (overlap (uncertain)); term |
| 13 | in the last-exon window (the 50-base rule) | [c.4307_4320del (p.Leu1436fs)](https://www.ncbi.nlm.nih.gov/clinvar/variation/632753/) | B (overlap (uncertain)); term |
| 14 | whole-exon deletion rule | [c.(273+1_274-1)_(1116+1_1117-1)del](https://www.ncbi.nlm.nih.gov/clinvar/variation/209062/) | B (overlap (uncertain)); whole-exon deletion (5 exons, 843 coding nt) |
| 15 | whole-exon deletion rule | [c.54-1161_164+1603del](https://www.ncbi.nlm.nih.gov/clinvar/variation/53994/) | A (predicted to make no protein); term+whole-exon deletion (1 exons, 111 coding nt) |
| 16 | notation the rules could not parse | [c.(405+1_406-1)_(6132)del](https://www.ncbi.nlm.nih.gov/clinvar/variation/634918/) | unclassified (could not be classed by the rules); unparsable c. change |
| 17 | notation the rules could not parse | [c.(1)_(4374+1_4375-1)del](https://www.ncbi.nlm.nih.gov/clinvar/variation/634912/) | unclassified (could not be classed by the rules); unparsable c. change |
| 18 | titled under the older transcript NM_000492.3 | [c.743+416_1584+2988dup](https://www.ncbi.nlm.nih.gov/clinvar/variation/2443060/) | unclassified (could not be classed by the rules); no mapped term: none |
| 19 | drawn at random from Group A | [c.54-5940_273+10250del](https://www.ncbi.nlm.nih.gov/clinvar/variation/66105/) | A (predicted to make no protein); whole-exon deletion (2 exons, 220 coding nt) |
| 20 | drawn at random from Group A | [c.811del (p.Ser271fs)](https://www.ncbi.nlm.nih.gov/clinvar/variation/495959/) | A (predicted to make no protein); term |
| 21 | drawn at random from Group C | [c.1000C>T (p.Arg334Trp)](https://www.ncbi.nlm.nih.gov/clinvar/variation/7139/) | C (makes protein by consequence); term |
| 22 | drawn at random from Group C | [c.14C>T (p.Pro5Leu)](https://www.ncbi.nlm.nih.gov/clinvar/variation/35824/) | C (makes protein by consequence); term |

## Questions
1. Is a susceptibility allele such as the poly-T tract variant meaningful in a table that asks about 'makes no protein' versus 'makes protein'?
2. Is our rule for where a stop-gaining or frameshift change escapes decay (last exon, or within 50 bases of the last junction) a fair rule for CFTR?
3. Do any of the twenty-one records belong in a different group, and why?
4. Is there a standard field or tool we should have used instead of writing this rule?
5. Is anything in this packet misleading, over-claimed, or likely to be misread?

## How to reply
This section is filled in by the lab's maintainer, who chooses and contacts the reader and records where your reply lives. The lab's agents do not contact anyone.

## Where this came from
ClinVar records fetched on 2026-11-29 (2322 records); gnomAD v4.1.2 export, file SHA-256 e657edd598a2cfd6...; scripts and the full history, including two earlier tables that had defects, are in `benchmarks/gap_map_classifier/` (`results/RESULTS.md`, `done.md`, `failures.jsonl`).
