# Reader packet: please check twenty-two records (about 30 minutes; skipping some of Part 2 is fine)

[Maintainer: this packet is a draft written by the lab's agents. Approve or change it, fill in 'How to reply', and delete this line before sending.]

For one person outside the lab, such as a geneticist, a genetic counselor or someone who works with variant data. We are not asking you to endorse anything. We are asking you to look for what we got wrong. This is a draft, and **nothing here counts as a result until you or someone like you has read it**.

## What this is for, and what we did
Medicines called CFTR modulators act on CFTR protein that is made. We wanted a plain count of how much of the pathogenic variation recorded in ClinVar is *predicted*, from each record's own notation, to make no protein, so that people working on options for those variants can see how large that part is. It is a count of database records only.

A ClinVar search for CFTR records classed pathogenic or likely pathogenic returned 2322 records. After a fixed set of exclusions (below), 1491 could be sorted by a written rule into groups, using only each record's notation and ClinVar's consequence labels. This is our third version of that table: the first two had defects that we found and fixed, and the history is kept in the repository. We then asked how much each group accounts for in the gnomAD v4.1.2 population database, measured as the summed allele frequency of the records in each group (we call it 'weight'). One record dominated, so a limit we set in advance (no more than 15% of the weight in unclassified records) was exceeded, and we did not interpret the weights. The weight comparison was re-run twice after code reviews; the conclusion (limit exceeded, one record dominating) did not change, and the details are in `failures.jsonl`.

## What is not in the table
831 of the 2322 records are left out: 614 whose own fetched classification is not pathogenic or likely pathogenic (conflicting, uncertain, benign, drug response and a few others); 33 that ClinVar types as Microsatellite (this includes I507del, which ClinVar writes as a repeat, c.1516ATC[1]); 13 haplotype records; 170 with no c. change on an NM_000492 transcript; and 1 of another type. Groups A and C therefore leave out the Microsatellite-typed pathogenic records. The record for the poly-T tract (record 1 below) is **included**.

## What we are not claiming
Nothing about people with cystic fibrosis, who can or cannot take a medicine, or what a group means for treatment. A percentage of ClinVar records is **not** a percentage of people. gnomAD is mostly people not selected for CF.

## The rule in plain words (the full text is `done.md` in the repository)
Positions are c. numbers on the transcript NM_000492.4 (the MANE Select transcript), unless a record's title names the older NM_000492.3. 'Stop-gaining' means the same as 'nonsense'. 'Last junction' is the boundary between the second-to-last and last exon, after c.4242.
- **Group A, predicted to make no protein:** a stop-gaining or frameshift change that starts before c.4193 (that is, not in the last exon and not in the 50 bases before the last junction); a change ClinVar labels splice donor or splice acceptor, meaning the two bases at either end of an intron (these can also cause an in-frame exon skip, which we do not model); a deletion of whole exons whose coding length is not a multiple of three.
- **Group B, overlap (uncertain):** a stop-gaining or frameshift change that starts at c.4193 or later (it may escape decay and make a shortened protein); a change 3 to 8 bases inside an intron when ClinVar labels it only 'intron variant' (we read the start of a range only); start-loss or stop-loss; a whole-exon deletion whose coding length is a multiple of three.
- **Group C, makes protein by consequence:** missense, synonymous (some act through splicing, which we do not model) and small in-frame insertions or deletions. This includes F508del. 'Makes protein' means a protein is predicted from the consequence label to be made, not that it works.
- **Unclassified:** a leftover group: anything the rules cannot place, shown with the reason.
- When more than one rule applies, A beats B beats C: for example a whole-exon deletion with a splice label is A even if its coding length is a multiple of three. Records whose consequence labels fall in two different groups are left unclassified.

## Known gaps in our rule (checking these is welcome)
A whole-exon deletion is recognised only when both ends of the range are written as intron positions. The 3 to 8 base intron rule reads only the start of a range. We do not check that an intron offset sits next to an exon boundary. 26 notations could not be parsed at all. Records titled under the older transcript NM_000492.3 (51 included) might number differently from NM_000492.4; none of them is a canonical splice change that we could test against the exon boundaries, so we have not verified this, and Part 2 includes one so you can check it by hand if you are able.
One more detail: a second ClinVar record for the same deletion as F508del (c.1522_1524del, record 4072070, Group C) stays in the set when F508del (record 7105) is set aside; it has no gnomAD row, so it adds no weight.

## The table you are being asked to check (counts of ClinVar records, not people)
| Group | ClinVar records | Share of the 1491 |
|-|-|-|
| A, predicted no protein | 1056 | 70.8% |
| B, overlap (uncertain) | 77 | 5.2% |
| C, makes protein by consequence | 294 | 19.7% |
| Unclassified | 64 | 4.3% |

## Part 1: ten well-known records (not a representative sample)
These are the ten with the most gnomAD weight once F508del (record 7105) is set aside, so most are well-known alleles whose group a geneticist can confirm in seconds. Agreement here says little about the harder parts of the rule; Part 2 is for those. Please open each ClinVar page and tell us whether our group fits the rule above.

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

Record 1 alone accounts for 81.5% of the weight with F508del removed (the whole unclassified group accounts for 81.8%). In our fetch it is an ordinary record: ClinVar classification 'Pathogenic/Likely pathogenic' (criteria provided, multiple submitters, no conflicts); ClinVar consequence label 'intron variant'; the rules could not parse its notation. A web snippet, which we have **not** checked, says ClinVar also describes it as a susceptibility variant with variable penetrance, so a ClinVar 'pathogenic' label for it may not mean what the word suggests. The gnomAD export shows an allele frequency of about 0.029; the snippet said about 3.6% in genomes, and we have not explained the difference.

## Part 2: 12 edge cases, drawn by a seeded random sample (seed 20261129) from parts of the rule that Part 1 does not test
Please tell us whether our group is right and whether the rule text, applied by hand, gives the same answer. Skipping some is fine.

| # | Why it is here | ClinVar record | Our group, and how the rules got there |
|-|-|-|-|
| 11 | stop-gaining or frameshift, within the 50 bases before the last junction (c.4193 to c.4242) | [c.4201G>T (p.Glu1401Ter)](https://www.ncbi.nlm.nih.gov/clinvar/variation/53919/) | B (overlap (uncertain)); term; ClinVar label(s): nonsense |
| 12 | stop-gaining or frameshift, within the 50 bases before the last junction (c.4193 to c.4242) | [c.4199del (p.Cys1400fs)](https://www.ncbi.nlm.nih.gov/clinvar/variation/551804/) | B (overlap (uncertain)); term; ClinVar label(s): frameshift variant |
| 13 | stop-gaining or frameshift, in the last exon (c.4243 onward) | [c.4315C>T (p.Gln1439Ter)](https://www.ncbi.nlm.nih.gov/clinvar/variation/2846977/) | B (overlap (uncertain)); term; ClinVar label(s): nonsense |
| 14 | labelled only 'intron variant', 3 to 8 bases inside an intron (Group B rule) | [c.1766+5G>A](https://www.ncbi.nlm.nih.gov/clinvar/variation/53380/) | B (overlap (uncertain)); term; ClinVar label(s): intron variant |
| 15 | labelled only 'intron variant', 3 to 8 bases inside an intron (Group B rule) | [c.1766+5G>T](https://www.ncbi.nlm.nih.gov/clinvar/variation/48685/) | B (overlap (uncertain)); term; ClinVar label(s): intron variant |
| 16 | whole-exon deletion | [c.(2988+1_2989-1)_(3468+1_3469-1)del](https://www.ncbi.nlm.nih.gov/clinvar/variation/209048/) | B (overlap (uncertain)); whole-exon deletion (3 exons, 480 coding nt); ClinVar label(s): no label |
| 17 | whole-exon deletion that also carries a splice label | [c.2620-674_3367+232del](https://www.ncbi.nlm.nih.gov/clinvar/variation/1275739/) | A (predicted to make no protein); term+whole-exon deletion (5 exons, 748 coding nt); ClinVar label(s): splice acceptor variant, splice donor variant |
| 18 | notation the rules could not parse | [c.(1)_(4374+1_4375-1)del](https://www.ncbi.nlm.nih.gov/clinvar/variation/634912/) | unclassified (could not be classed by the rules); unparsable c. change; ClinVar label(s): no label |
| 19 | no consequence label we map to a group | [c.2805_2810delinsTCAGA](https://www.ncbi.nlm.nih.gov/clinvar/variation/439069/) | unclassified (could not be classed by the rules); no mapped term: none; ClinVar label(s): no label |
| 20 | titled under the older transcript NM_000492.3 | [c.(2908+1_2909-1)_(3367+1_3368-1)del](https://www.ncbi.nlm.nih.gov/clinvar/variation/209055/) | B (overlap (uncertain)); whole-exon deletion (3 exons, 459 coding nt); ClinVar label(s): no label |
| 21 | drawn at random from Group A | [c.2051_2052delinsG (p.Lys684fs)](https://www.ncbi.nlm.nih.gov/clinvar/variation/35837/) | A (predicted to make no protein); term; ClinVar label(s): frameshift variant |
| 22 | drawn at random from Group C | [c.14C>T (p.Pro5Leu)](https://www.ncbi.nlm.nih.gov/clinvar/variation/35824/) | C (makes protein by consequence); term; ClinVar label(s): missense variant |

## Questions
1. Is a susceptibility allele such as the poly-T tract variant meaningful in a table that asks about 'makes no protein' versus 'makes protein'?
2. Is our rule for where a stop-gaining or frameshift change escapes decay (the last exon, or within 50 bases of the last junction) a fair rule for CFTR?
3. Do any of the twenty-two records belong in a different group, and why?
4. Is there a standard field or tool we should have used instead of writing this rule?
5. Is anything in this packet misleading, over-claimed, or likely to be misread?

## How to reply
To be filled in by the lab's maintainer, who chooses and contacts the reader and records where the reply lives. The lab's agents do not contact anyone.

## Where this came from
ClinVar records fetched on 2026-11-29 (2322 records); gnomAD v4.1.2 export (SHA-256 begins e657edd598a2cfd6); scripts and the full history, including two earlier tables that had defects, are in `benchmarks/gap_map_classifier/` (`results/RESULTS.md`, `done.md`, `failures.jsonl`).
