# Sensei Ewok Research

Open-source research notes from Sensei Ewok's CF Lab. This is a
knowledge base and an ideas inventory, kept openly so a stranger can check
it. Alongside the notes it holds small, single-purpose tools under `tools/`, built
so the CF community can run and check them. It is not a clinical product.

```text
               .               .
                          .
                         .
 o o o o o o o o o o \     / o o o o o
 | | | | | | | | | |  )   (  | | | | |
 | | | | | | | | | |  )  . ( | | | | |
 o o o o o o o o o o /      \  o o o o

                           .

                               .
```

*A cell membrane drawn in plain line characters as two rows of small circles with lines between them, crossed right of center by one narrow channel standing slightly open; a few dots drift above it, one is inside, and two have passed below.*

> *If a wall has a door, patience is the slow work of learning where the hinge is, and writing down each place it was not.*

**Research notes, a catalog of 357 sources and what each permits, a 3D model of the CFTR protein from four published structures, and a ledger of our own mistakes.** Research, not medical advice.

## What this is

This repository is the lab's notebook, kept where anyone can read it. The notes are plain Markdown and need no toolchain. Every claim in them that a stranger could check carries a label: `[verified]` with its source and the date we checked, `[unverified]`, or `[hypothesis]`, so you can see at a glance what we know, what we think and what we have not confirmed. [How to read claims](#how-to-read-claims) explains the three.

Beside the notes are the things the notes rest on. The **source catalog**, [`sources/catalog.yaml`](sources/catalog.yaml), records every external source we rely on and what its publisher permits. On 2026-11-28 it held 357 sources (`updated: 2026-11-28`), counted from the file: 21 a tool may fetch after reading the site's `robots.txt`, 25 APIs with a recorded usage policy, 307 a person must download by hand, 3 refused by their publisher and 1 that needs a written request. Our tools may use nothing the catalog does not allow, and no restricted third-party source document (such as a registry PDF) is committed here; those reports are linked and checksummed, whereas openly licensed structures (four CC0 PDB `.cif.gz` files with [`tools/cftr-model/data/ATTRIBUTION.md`](tools/cftr-model/data/ATTRIBUTION.md)) and public ClinicalTrials.gov API v2 snapshot records (`tools/trial_atlas/snapshot.json`) carry their required attribution. Five **agent skills** under `.claude/skills/` cover reading CFF and ECFS registry reports, reading genotype and variant figures across six registries, running the trial endpoint atlas pipeline, and grounding public sentences. No registry scientist has reviewed the guides yet, so they are reading aids, and we compare no figure from one registry with another.

The **CFTR model**, [`tools/cftr-model/`](tools/cftr-model/README.md), is an interactive 3D drawing of the human CFTR protein built from four published structures (6MSM, 5UAK, 8EIQ and 8EJ1, from the Protein Data Bank), numbered as in UniProt P13569. It draws one point per amino acid each structure places and says plainly what it leaves out: no pore, no gate, no medicine, no motion, and nothing about what any person with CF can expect. Residue 508 is marked where a structure has it and shown as a gap where the file says it is absent, as it is in two of the four. The website's [CFTR model](https://senseiewok.ai/cf/cftr/) page is the same model with the same tables. The picture at the top of this page is an emblem, a door in a wall standing a little open: it is not a diagram of CFTR or of how it works, it is not the model, and it shows no treatment.

The **ledger**, [`ledger/`](ledger/), logs the real mistakes caught in our working sessions and holds the stated prediction ledger ([`ledger/predictions.jsonl`](ledger/predictions.jsonl)) with its validator, recording one prediction at a time under the discovery protocol. [`proposals/`](proposals/) holds changes to sibling repositories that an agent could not or should not apply directly, each with its evidence and a verification step.

What this is not: a medical device, clinical guidance, or a place for patient data. We do not interpret anyone's genotype, recommend or dose any medicine, or predict any person's outcome. Clinical decisions belong with licensed care teams.

## Try it

The notes need nothing: open any `.md` file. The tools need Python; each has its own README and dependency list under `tools/`.

```sh
python tools/cftr-model/serve.py                 # the CFTR model at http://127.0.0.1:8080/ , this computer only
python tools/sources/fetch_sources.py --manual   # the sources a person must download by hand; prints a list, fetches nothing
cd tools/sources && python -m unittest -v        # the source tools' tests, no network; needs PyYAML (see tools/sources/requirements.txt)
```

The model needs a browser with WebGL2; without it the page still reads, because every fact is also written out as text and tables. Rebuilding the model's data from the four structure files, and the browser tests that need Playwright, are in [`tools/cftr-model/README.md`](tools/cftr-model/README.md); the fetcher's options and what it will not do are in [`tools/sources/README.md`](tools/sources/README.md).

## What's inside

The [Layout](#layout) table below lists every path with what it is and its status. In short: the notes at the top level and under `landscape/` (indexed in [`landscape/README.md`](landscape/README.md)); the catalog and its rules under `sources/`; the directory of verified international CF organizations under `resources/`; derived model and benchmark outputs under `data/`; the 12 tool packages under `tools/` (`benchmark`, `cftr-model`, `checks_benchmark`, `claims`, `discovery`, `leads`, `registry-extract`, `resources`, `skill_trial`, `sources`, `trial_atlas`, `variant_profile`, plus a pointer under `tools/evidence/` for the evidence loop in `cf-skills`); the five agent skills under `.claude/skills/`; `proposals/`; `ledger/`.

## How we check it

- **Labels on claims.** `[verified]` carries a source and a date; anything else is not to be cited as fact.
- **Scripts that fail on invented text.** `tools/sources/check_numbers.py` flags every number in a draft that its evidence does not contain, and arithmetic must be listed with its sum (`564  # 127 + 437`) so a person can check it. `check_source_overlap.py` measures the longest run of words a draft shares with the report it was written from, fails above a limit (stricter for a registry that asks permission before its content is reproduced) and flags quotations longer than eight words. A pass means the numbers exist in the evidence, not that each sits on the right claim; a second model still reads each claim beside its evidence.
- **The model's numbers come from files.** `tools/cftr-model/build_traces.py` reads the structure files and UniProt, compares every placed residue with UniProt's sequence and refuses to continue if one disagrees without its file saying so. Its tests check that the fit recovers a known rotation, that the generated page blocks match the data and, in a real browser, that every answer a research tool gives equals a value recomputed from the data. Tests that can never fail prove nothing, so the guards were also checked by breaking the code on purpose; the record is in the tool's README and in [`proposals/2026-10-05-cftr-model-review.md`](proposals/2026-10-05-cftr-model-review.md).
- **Reproducible sources.** `sources/manifest.json` records the SHA-256 of the exact bytes an extraction ran against, so a stranger can download the same report from its publisher, confirm the hash and reproduce the result without us hosting a copy.
- **Every pull request runs the tests.** [`.github/workflows/ci.yml`](.github/workflows/ci.yml) runs the offline tests and checks under `tools/` on every pull request and every push to `main`; to run them locally, use the commands in that file (for example `cd tools/sources && python -m unittest -v`, with PyYAML installed). Tests that need a browser or the network are listed there and not run.
- **A ledger, not a scoreboard.** Every caught mistake is recorded with what caught it. The website's [Evidence](https://senseiewok.ai/evidence/) page shows the catalog counts, one evidence record and three ledger entries exactly as recorded.

## Working with the other lab repositories

This repository is one of three that sit side by side; the control repository, [`cf-lab`](https://github.com/senseiewok/cf-lab), holds the shared agent rules. Start agent sessions from the `cf-lab` folder where you can, and add this one as a working directory: its section [Working across the sibling repos](https://github.com/senseiewok/cf-lab/blob/main/AGENTS.md#working-across-the-sibling-repos) says how, and what does and does not load.

If you do start a session here, `.claude/settings.json` keeps the same secret-file deny rules as `cf-lab`, so the agent may not read `.env` files, keys or credential folders. A change that spans repositories is one pull request in each.

## To our CF community

To people living with cystic fibrosis, families, caregivers and researchers: this is the notebook of a small, independent lab, and you are welcome to read over our shoulder. What is here is for examining evidence: notes that say how sure we are, a record of what each source permits, a model of a protein that shows only what four published files show, and a list of the mistakes we have made, so you can judge for yourself how carefully we work. None of it is medicine or medical advice; we do not interpret anyone's genotype or say what any person can expect, and clinical decisions belong with a care team. The sixty-five roses on the lab's [CF story](https://senseiewok.ai/cf/) page are our tribute, independent of the Cystic Fibrosis Foundation and not an emblem. You deserve care, dignity and room for ordinary life, and you owe no one an inspiring story. One concrete ask: the CFTR model is a draft, and we would like a person with CF, or someone who cares for one, to read its wording before it leaves draft. If a sentence there, or anywhere here, is unclear or lands wrong, write to us through the lab's [Contact page](https://senseiewok.ai/contact/) and quote it; we will change it and say what changed.

With care,

Sensei Ewok

```text
                        /\
_______________________/__\_______________
                      /     \
                     /   :   \
                    /         \
                  /      :      \
                /                 \
               /         |         \
              /                     \
            /            |            \
          /                             \
         /               |               \
```

*A straight road drawn in plain line characters runs in perspective from the bottom of the picture to a small pyramid on a level horizon, through an otherwise empty desert.*

> *You will cross the desert to find what you already carry. That is not a
> disappointment. That is the whole point of crossing.*

The notes below are that road: what we know, what we think, and what we have not
verified yet, in that order. Read them the way you'd read a map, not a promise.

> **Not medical advice.** Nothing here diagnoses, treats, or recommends dosing. No patient data (PHI) belongs in this repo. Anything touching a real patient goes through care teams. See the [disclaimer](#disclaimer).

## Layout

| Path | What it is | Status |
| --- | --- | --- |
| [`cystic-fibrosis.md`](cystic-fibrosis.md) | Disease knowledge base — pathophysiology, CFTR, clinical landscape | v1 |
| [`cff-goals.md`](cff-goals.md) | CFF's 2026–2030 plan, community input, and what is or is not public for 2026–2027 | research note, checked 2026-10-03 |
| [`cf-ai-ideas.md`](cf-ai-ideas.md) | AI agent / skill / MCP ideas for CF research, organized by tier and ROI | draft |
| [`landscape/medical-ai-landscape.md`](landscape/medical-ai-landscape.md) | Verified external projects, repos, and references in medical AI / agent skills | draft |
| [`landscape/cf-repositories.md`](landscape/cf-repositories.md) | Curated GitHub CF/CFTR research and software repositories, with license and validation cautions | snapshot, checked 2026-10-03 |
| [`landscape/registry-data-access.md`](landscape/registry-data-access.md) | What the CF registry publishers do and do not permit programmatically, where to download their reports, and a draft permissions email | tested 2026-10-04 |
| [`sources/catalog.yaml`](sources/catalog.yaml) | Every external source we rely on, with its access permission (`fetch`, `api`, `manual`, `request`, `forbidden`), URL, and verification status. Agents read this instead of guessing | v1, 2026-10-04 |
| [`sources/README.md`](sources/README.md) | The rules an agent must follow when reading the catalog, and why no source PDFs are committed | v1 |
| [`landscape/antibiotic-stewardship-cf.md`](landscape/antibiotic-stewardship-cf.md) | A short argument for antibiotic stewardship in CF, its five claims each checked against the primary papers, with exact quotes, links and limits | research note, read 2026-10-07 |
| [`landscape/cftr-structures.md`](landscape/cftr-structures.md) | The four published structures of human CFTR behind the model, how they were fitted onto one another, what each file declares, and what the model does not show | research note, checked 2026-10-05 |
| [`tools/cftr-model/`](tools/cftr-model/README.md) | An interactive 3D model of CFTR from those structures (WebGL2, no libraries), research tools (look up a residue, measure a distance, layers from UniProt, export), the build that ties every number to its file, and its tests. | draft, in review |
| [`films/measured-shapes-cftr/`](films/measured-shapes-cftr/README.md) | Companion non-binary archive for *Measured Shapes: A CFTR Gallery* (24-entry citation sheet, RCSB query, SHA-256 provenance, v3 CVD palette check, EN/`es-MX` captions, and local 24-structure viewer manifest hooking into `tools/cftr-model/`). | published companion, 2026-12-01 |
| [`tools/sources/`](tools/sources/README.md) | Fetches what the catalog permits, prints browser instructions for the rest, writes a SHA-256 manifest for reproducibility | working, smoke-tested 2026-10-04 |
| [`tools/claims/`](tools/claims/README.md) | Checks a file of claims against the evidence each cites: an exact quote, every number in the quote or worked out from it, a written scope for widening words and absence claims, and a stated basis for inferences. It does not prove that a quote supports its sentence | draft, in review |
| [`tools/variant_profile/`](tools/variant_profile/README.md) | Prints what ClinVar states about one protein variant in one gene, each value beside the API field it came from, through the NCBI E-utilities API. It takes a variant, never a person, and interprets nothing | tests run offline against recorded API answers (retrieved 2026-10-07 and 2026-10-08) |
| [`landscape/README.md`](landscape/README.md) | Index of all topical dossiers, cross-registry analyses, and dated grounding reports under `landscape/` | working, 2026-10-25 |
| [`resources/resources.yaml`](resources/resources.yaml) | Verified international directory of Cystic Fibrosis foundations, registries, and support resources | working, 2026-10-25 |
| [`data/`](data/) | Simulated biophysical trajectories and derived benchmark outputs generated by scripts under `tools/` | working, 2026-10-25 |
| [`evidence/`](evidence/) | Offline JSONL evidence records and citation verification ledgers | working, 2026-10-25 |
| [`sealed/`](sealed/) | Rule-vs-rule reference fixture (`sealed/key.json`) for offline trial-atlas self-checks (real human blind keys are git-ignored) | working, 2026-10-25 |
| [`tools/skill_trial/`](tools/skill_trial/README.md) | With-and-without trials of agent guidance on the local worker, and the checkers that judge them (page basics, ASCII art, skill discovery). Used by [`proposals/2026-10-07-public-skills-trial.md`](proposals/2026-10-07-public-skills-trial.md) | working, 2026-10-07 |
| [`tools/discovery/`](tools/discovery/README.md) | Deterministic biophysical and kinetic simulation modules (114 registered modules across 6 disciplines + 59 formal proof & stochastic thermodynamics bridge suites), indexed in `tools/discovery/README.md` and `cf-lab/.claude/skills/cf-research-context/references/biophysical-index.md` and audited by `discovery_council.py` | working, 2026-11-06 |
| [`tools/trial_atlas/`](tools/trial_atlas/README.md) | ClinicalTrials.gov API v2 snapshot pipeline, schema validator, and endpoint comparator for the Trial Endpoint Atlas | working, 2026-10-21 |
| [`tools/resources/`](tools/resources/README.md) | Schema validator, robots/conduct-checked intake helper, and integrity checks for the international CF resource directory (`resources/resources.yaml`) | working, 2026-10-25 |
| [`tools/leads/`](tools/leads/README.md) | Validator and Markdown renderer for the research leads register (`leads/leads.json` -> `leads/LEADS.md`) | working, 2026-10-25 |
| [`tools/registry-extract/`](tools/registry-extract/README.md) | Schema validator and deterministic extractor for annual CF registry summary tables (`SCHEMA.md`, `row_schema.json`) | working, 2026-10-25 |
| [`tools/benchmark/`](tools/benchmark/README.md) | Offline claim-support and evidence-discipline evaluation benchmark and feature scorer | working, 2026-10-25 |
| [`tools/checks_benchmark/`](tools/checks_benchmark/README.md) | Frozen 25-task benchmark suite evaluating deterministic claim and number checkers | working, 2026-10-25 |
| [`tools/curvature-screen/`](tools/curvature-screen/README.md) | A statistical screening check for decay curves and lists of event durations, with its briefing, benchmarks on public datasets and CFTR simulations. Not tested on CFTR recordings | simulation and public data only, 2026-11-14 |
| [`tools/mucus_tracks/`](tools/mucus_tracks/README.md) | A simulator and classifier for particle tracks in three known diffusion modes, and a crossing-fraction model, with a pre-registration. Simulation only, no tracking data used | stage 1, simulation, 2026-11-28 |
| [`tools/readiness/`](tools/readiness/README.md) | Readiness label extractor for cystic fibrosis machine learning papers: extracts cohort size, split type, external validation, and headline metric with verbatim source sentences to prevent overclaiming | working, 2026-11-15 |
| [`SECURITY.md`](SECURITY.md) | Security policy, data boundaries, and vulnerability reporting instructions | v1 |
| [`.claude/skills/ecfspr-report-reading/`](.claude/skills/ecfspr-report-reading/SKILL.md) | Agent skill: how to read an ECFSPR annual report (2020 to 2024) before extracting numbers. Every quotation and layout claim was checked against the report text; see its provenance note | draft, content review pending |
| [`.claude/skills/cffpr-report-reading/`](.claude/skills/cffpr-report-reading/SKILL.md) | Agent skill: how to read a CFFPR Annual Data Report (2020 to 2024) before extracting numbers: who is counted, how a value is made, what changed between years and what the reports warn about | draft, content review pending |
| [`.claude/skills/cf-genetics-reading/`](.claude/skills/cf-genetics-reading/SKILL.md) | Agent skill: how to read genotype and CFTR-variant figures in six registries' reports and the CFTR-France variant lists before extracting or comparing a number | draft, content review pending |
| [`.claude/skills/trial-atlas-pipeline/`](.claude/skills/trial-atlas-pipeline/SKILL.md) | Agent skill: the general rules for the trial endpoint atlas (order of work, approval gates, privacy, stop rules), with dated lessons from real runs kept apart until promoted | draft, in review |
| [`.claude/skills/source-grounding/`](.claude/skills/source-grounding/SKILL.md) | Agent skill: how a public sentence is grounded (computed, registry statement, open-access definition, lab position), what each checker proves and does not, and packets for a local worker | draft, in review |
| [`tools/evidence/`](tools/evidence/README.md) | Pointer: the evidence loop moved to the portable skill `cf-skills/.claude/skills/cf-evidence-loop`. Run it here with `EVIDENCE_CATALOG` set to `sources/catalog.yaml` | moved 2026-10-04 |
| [`.claude/settings.json`](.claude/settings.json) | Claude Code deny rules for a session started here: no reading `.env` files, keys or credentials. The same list as `cf-lab` | v1, 2026-10-06 |
| [`leads/`](leads/README.md) | The public register of research leads: ideas, questions and sources worth following that are not yet tasks, each with its evidence tier, the data it needs and what the catalog permits, its guard and what it must not claim. `LEADS.md` is rendered; `tools/leads/` holds the renderer, the checker and their tests | seeded 2026-10-10 |
| [`proposals/`](proposals/README.md) | Proposed changes to sibling repos, council decisions, and governance records (indexed by status in [`proposals/README.md`](proposals/README.md)), with evidence and a verification step for each | indexed 2026-11-06 |
| [`ledger/`](ledger/) | Session error logs and the stated prediction ledger ([`predictions.jsonl`](ledger/predictions.jsonl)) with its validator, recording each prediction, its refutation test, prior art, standard method, and outcome | error logs and PRED-0001 seeded, 2026-11-14 |

## How to read claims

Every factual claim that could be checked by a stranger is labeled with one of:

- **`[verified]`** — confirmed against a live source (repo, citation, or official page) on the date written. The source + date are given inline.
- **`[unverified]`** — plausible but not independently confirmed. Treated as a hypothesis. Do not cite these as fact.
- **`[hypothesis]`** — our own idea or inference, not a claim about the external world.

If you add or edit a claim, update its label and, for `[verified]`, keep the source link and the date you checked it.

Alongside the inline `[verified]`, `[unverified]`, and `[hypothesis]` labels, newer dossiers under `landscape/` and `proposals/` also declare the answer tiers T0 to T3 introduced in [`proposals/2026-10-08-antihallucination-strategy.md`](proposals/2026-10-08-antihallucination-strategy.md) and codified in the lab's `cf-research-context` skill. In that proposal, text from a summary, a search snippet or memory is T0 and for orientation only, a note needs T1 (a quote from a primary source with its id and date), and a public claim needs T2 (T1 plus a script check and a different model's check). So before relying on a claim here, find its exact passage in the source; [`tools/claims/README.md`](tools/claims/README.md) describes a checker for a file of such claims, and what it cannot prove.

## Working conventions

This repository does not take outside contributions (see [CONTRIBUTING.md](CONTRIBUTING.md)). These are the lab's own working conventions, for the maintainer and the AI agents that work here.

- Markdown, sentence-case headings, short paragraphs, tables over prose where they aid scanning.
- Prefer editing an existing file over creating a new one; add a new file only when there's no existing home.
- Notes stay readable with no toolchain. A stranger should be able to read every `.md` here without installing anything.
- Code lives under `tools/`, one directory per tool, each with its own dependency list and README. Nothing outside `tools/` needs dependencies.
- Never commit secrets, patient data, or third-party report PDFs. Source documents are linked and checksummed, not redistributed — see [`landscape/registry-data-access.md`](landscape/registry-data-access.md).
- Reference external work by stable URL + access date, not by star count alone (star counts change).

## Disclaimer

This repository contains research notes, ideas, and references. It is not a medical device, not clinical guidance, and does not contain or request patient-identifiable data. Clinical decisions belong with licensed care teams.

## Licenses

Notes and documentation are licensed under [CC BY 4.0](LICENSE). Code under `tools/` is MIT ([tools/LICENSE](tools/LICENSE)). The five agent skills under `.claude/skills/` each declare CC0-1.0 in their frontmatter. Source documents published by registries are not covered by these licenses and are not redistributed here; short quotations are attributed to their report and year.
