# Council record, 2026-11-29: what to do after the gnomAD mass comparison

**Decided by agents; not human-reviewed.** A later reader should not take this as sign-off. Evidence tier T0. The controlling agent that took the decision between the two seats was a Sonnet 5.5 model (Anthropic family), the same family as both seats.

## Seats
Two Sonnet 5.5 subagents (Anthropic family), each given the committed `RESULTS.md`, the done file and an earlier council record, and told that no edits and no web access were allowed. One was a decision seat, one a skeptic told to argue against more work. No non-Anthropic family took part; an Opus-family reviewer saw the code in earlier rounds, not this decision.

## Statements given to the seats (T0: web search snippets, none checked against ClinVar or CFTR2)
ClinVar variation 242535 is the CFTR poly-T tract variant c.1210-12T[5] (5T). The snippets say ClinVar classes it as a pathogenic susceptibility variant with variable penetrance; that penetrance depends on the TG repeat length on the same allele (TG12 and TG13 raise susceptibility) and on other variants; that it is common in the general population (about 3.6% in gnomAD genomes) and is mainly linked to male infertility and nonclassic disease; and that one submitter classes 9T as benign. Nothing about modulator response was found.
The lab's own finding: this single record carries 81.8% of the F508del-removed gnomAD mass and exceeds the pre-registered 15% unclassified-mass cap.

## What each seat said
- **Decision seat:** make variable-penetrance records their own reported group in a new, labelled fifth look, written before any number is read, with a band-blind identification rule; first prepare a plain-language reader packet; queue the pocket inventory and the count-only ChEMBL look; drop the access map for now; list the human-only items.
- **Skeptic seat:** stop this line. A fifth look written after seeing why the fourth failed is forking paths; gnomAD is the wrong denominator for a people-level question whichever way records are grouped; R117H would be the next contaminant and nobody on the team can write penetrance rules; an outside geneticist would see the 81.8% cell and stop reading at the run history. Write one closing note, put the finding first, and do not apply a post-hoc exclusion that produces a clean number.

## Decision (taken by the controlling agent between the two seats)
1. **Do not run a fifth look.** Keep the identification rule as a recorded option (`done.md`, Addendum 4) so any later look is the maintainer's labelled choice.
2. **Write the reader packet and reorder `RESULTS.md`** so the finding leads and the run history sits below it (`READER_PACKET.md`, `results/RESULTS.md`, both generated from the JSON).
3. **Queue, not now:** the pocket inventory; the count-only ChEMBL look (needs the maintainer's approval). **Drop for now:** the sourced access map, to be rescoped as its own proposal because its figures need primary sources at a scale not available here.
4. **Human-only, not decided by any council:** naming and contacting the outside reader, and approving or changing what they are asked to check (the packet's records and questions are a draft written by agents for the maintainer to approve or change); any push, merge or publication; whether a cap-exceeded table is published; asking CFF and Johns Hopkins for CFTR2 permission or supplying other data; admitting new sources; confirming the 5T and R117H labels against ClinVar and CFTR2; closing or amending PRED-0020; budget and deadline; any wording touching the maintainer's personal link to CF; any claim about what a band means for people, eligibility or treatment.

## Review of the written outputs
An Opus-family reviewer read RESULTS.md, READER_PACKET.md, this record and Addendum 4 blind before any pull request and found ten problems (a contradiction about whether the 5T record is included, a miscount of defective runs, a ten-record sample biased toward easy agreement, hedges lost in short labels, 5T statements read as fact, an incomplete description of what is excluded, a headline percentage open to misquotation, and others); all were applied, and the delta went back for a second round.

## Still outstanding
No outside reader; no non-Anthropic review of the code or this decision; the 5T statements are unchecked snippets; known gaps in `RESULTS.md` (26 unparsable notations, untested NM_000492.3 numbering, intron rule reads one end of a range, poly-T and other repeat-notation records excluded or unclassified).

## Pins
ClinVar fetch date 2026-11-29 (2,322 records); gnomAD v4.1.2 export, SHA-256 in `results/mass_comparison_run4.json`; script SHA-256 values in the results JSON files; 5T record: ClinVar uid 242535, source for its description: an unchecked web snippet.
