# ChEMBL feasibility look for CFTR potency data (count-only)

ChEMBL release ChEMBL_37, target CHEMBL4051 (human CFTR), one complete look under `../done.md`. Counts, per-assay summaries (assay id, document id, stratum tag, number of compounds, range and spread) and per-document bibliographic rows (document id, type, journal, year, first author) only: no compound identifiers, structures or individual potency values were kept. Data: ChEMBL, CC BY-SA 3.0. Evidence tier T0 until a person outside the lab reads it; this is a feasibility record, not a result.

## Reading, as pre-registered: **BORDERLINE**
The larger of the two strata that can satisfy the reading (potentiator, corrector) has **5** qualifying journal documents; 10 are needed to proceed to a pre-registered test, and 5 to 9 is "borderline", for the maintainer to decide. A qualifying document is a journal article (not a patent or deposition) with at least one assay of at least 20 distinct parent compounds and a median-collapsed pChEMBL range of at least 1.0, after removing rows ChEMBL flags as potential duplicates. Stratum tags come from keywords in the assay description and are a heuristic.

| Stratum | Qualifying assays | of which spread (IQR) at least 0.5 | Qualifying assays if duplicates were kept | Qualifying journal documents | Distinct first authors | Qualifying patent or dataset documents (not counted) |
|-|-|-|-|-|-|-|
| potentiator | 7 | 7 | 7 | 5 | 5 | 1 |
| corrector | 3 | 2 | 3 | 3 | 3 | 0 |
| inhibitor | 3 | 2 | 3 | 3 | 3 | 0 |
| other | 7 | 7 | 7 | 6 | 6 | 1 |
| no description | 0 | 0 | 0 | 0 | 0 | 0 |

Inhibitor, other and no-description assays are shown for information and cannot satisfy the reading.

## What the data look like
- 3728 activities on the target in all; 1329 pass the frozen filter (a pChEMBL value and relation "="), in 142 assays from 67 documents (56 publication, 7 patent, 4 dataset).
- 20 assays in all strata have at least 20 distinct parent compounds after duplicate removal; 20 of them also span a range of at least 1.0, so the range rule screened none out.
- By activity type, with a pChEMBL value present / absent: %MAX 0 / 41; ACTIVATION 0 / 28; ACTIVITY 0 / 916; AUC 0 / 3; EC50 1165 / 221; EFFICACY 0 / 3; EMAX 0 / 241; FC 0 / 27; IC50 144 / 14; INHIBITION 0 / 118; KD 17 / 2; KI 3 / 0; KON 0 / 310; K_OFF 0 / 310; MAX ACTIVATION 0 / 33; PEC50 0 / 1; RATIO 0 / 1; VMAX 0 / 130.
  Records with no pChEMBL value (so outside the frozen filter) include ACTIVITY 916, KON 310, K_OFF 310, EMAX 241, EC50 221, VMAX 130. This look did not examine which strata those records belong to, so it cannot say how much potentiator or corrector data lie outside the filter; a "borderline" or "could not test" here reads as "not enough pChEMBL-grade data", not "not enough data".
- Assays by type (among filtered activities): {'B': 1248, 'F': 81}. Assay variant: {'F508del': 744, 'none stated': 509, 'G551D': 31, 'N1303K': 31, 'F508del,G551D': 7, 'W1282X': 4, 'UNDEFINED MUTATION': 3}.
- Rows flagged as potential duplicates: 148; validity comments: {'none': 3711, 'Outside typical range': 16, 'Potential transcription error': 1}; relations among potency types: {'=': 1342, '<': 141, '>': 40, 'none': 39, '~': 3, '<=': 1}.

## What this means for the parked test
The parked proposal (revision 2, in the maintainer's scratch folder, not committed) ends its test as `could_not_test` when fewer than 10 held-out series qualify. In document terms the larger stratum reaches 5 (potentiator 5, corrector 3), below that floor of 10. Documents are only a screen for series: structure clustering can merge documents into fewer series or split one patent or deposition into many, so the true number of series could be lower or higher.
The keyword rule filed 6 qualifying journal documents under "other", more than either stratum that can satisfy the reading; it may be sending activator or agonist assays there. The rule is frozen; a corrected rule would be a labelled second look, not an edit.
Among the filtered activities most are in assays of one variant (F508del) or with no variant stated, so the data mix channel variants. These are observations; whether to keep the test parked, drop it or rescope it is the maintainer's decision.

## Not claimed
Nothing about drug design, efficacy or people. ChEMBL potency comes from many labs, cell systems and assay formats; a count says how much data exist, not that they are comparable.
