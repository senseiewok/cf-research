# benchmarks/ledger_reread

A plan for a blind cross-family re-read of the lab's recorded prediction outcomes `PRED-0003` to `PRED-0018`, paid from the monthly API credit. This file is instructions and a map only. Nothing here has been run, no model was called while writing it, and no key appears in it.

**Not medical advice.** This checks how the lab's own benchmark pull requests read to a second model. It is a process check on lab code and records, not a scientific result about CF, and it does not involve any person outside the lab.

## What the re-read can and cannot do

- The existing tool (`tasks/claude_credit/review_pr.py` in `cf-lab`) reviews **one GitHub pull request** at a time, blind. The reviewer gets the diff, the pull request title, the stated purpose, and registry records for DOIs on added lines. It does not get the checks, the comments, the schedule's prompt or any other review.
- So each ledger entry is mapped below to the merged pull request that added its `done.md`, code and results. One packet is one pull request, not one ledger entry. Two entries (`PRED-0003`, `PRED-0004`) share one pull request.
- **Blind to the ledger's verdict only in part.** The diff of each pull request includes the new row in `ledger/predictions.jsonl`, the benchmark's `results_*.json`, and often a `ledger.json`, all of which state the outcome. Several titles state it too (`refuted`, `supported`). To keep the reviewer on the code and the protocol, add `--exclude '^ledger/predictions\.jsonl$' --exclude '(^|/)ledger\.json$'` to each command below. Titles and result files remain; the read is blind to other reviews, not to the outcome.
- **Agreement is weak evidence.** A second model that finds nothing wrong has read one diff once. It does not confirm a result, and a reviewer that finds nothing is not a pass for the pull request. Disagreement is worth a person's look; agreement is not a verdict.
- **It never sets the outside-reader flag.** Under validator v2 only a named human outside the lab can set `checked_by_outside_reader` or `outside_reader_status: human_outside_confirmed`. A model re-read records `reader_kind` only, with `outside_reader_status: not_yet_human`.

## Credit and pacing (read from `cycle.json` and `ledger.py status` on 2026-11-28)

- Credit and cap: $120.00. Granted 2026-11-05, expires 2026-12-06T16:00-08:00; the ledger stops calls 2 hours before that.
- `ledger.py status` today: $5.12 spent or reserved over 4 calls; $60.81 allowed so far at $7.70 a day; $15.40 available now; 7.7 days to the stop. Re-run it before each batch; these numbers move.
- Default model `claude-fable-5-2` at list price $8 per million input tokens and $40 per million output tokens (`prices_checked_on` 2026-11-21). Default effort `high`, `--max-tokens 24000`, `--max-input-tokens 250000`. One call must not be able to cost more than `max_call_usd` = $3.00 at worst case.
- The ledger is a **soft stop**: it sees only calls made through it and prices at list price. It is safe to spend the whole credit only while the account has no payment method or auto-reload. Compare the Console balance with `ledger.py status` once a week.

## PRED to pull request map

Repository `senseiewok/cf-research` unless stated. Facts from `gh pr view` / `gh pr diff` (read-only) and `git log` on 2026-11-28. Sizes are the unfiltered `gh pr diff` text.

| PRED | Outcome recorded | PR | Title | Files | Lines +/- | Diff chars | Too large to send whole? |
|-|-|-|-|-|-|-|-|
| 0003 | supported | 372 | feat(grounding): ship T-0940/T-0941/T-0942 benchmarks, PRED-0003/0004, and 4 super-grounded track dossiers | 31 | +1486 / -191 | 133,230 | no, likely fits |
| 0004 | supported | 372 (same packet as 0003) | as above | 31 | as above | 133,230 | no, likely fits |
| 0005 | supported | senseiewok/cf-skills 118 | feat(cf-answer-check): ship version 0.2 automated source-support & retraction checker (T-0924) | 10 | +1465 / -192 | 89,059 | no, likely fits |
| 0006 | supported | 374 | feat(readiness): extract CF ML readiness labels and evaluate benchmark (T-0931) | 7 | +817 / -2 | 57,916 | no, likely fits |
| 0007 | supported | 377 | feat(cff-2026): CFF 2026 priority radar, bilingual care-team guide, super-exon benchmark, and catalog admissions | 29 | +2485 / -98 | 208,475 | no, likely fits (mixed content) |
| 0008 | supported | 378 | feat(trial-atlas): T-0945 bilingual care-team rubric evaluator, PRED-0008 benchmark, and care_team_trials safety fixes | 5 | +1106 / -17 | 67,792 | no, likely fits |
| 0009 | supported | 381 | feat(trial-atlas): T-0944 CFF infection outcomes benchmark & PRED-0009 | 9 | +1503 / -0 | 103,928 | no, likely fits |
| 0010 | refuted | 382 | feat(theratype): T-0925 open CFTR modulator responsiveness benchmark & PRED-0010 refutation | 11 | +2041 / -140 | 128,688 | no, likely fits |
| 0011 | supported | 383 | feat(cryoem-potentiation): pre-registered PRED-0011 3D pocket proximity benchmark on PDB 8EIQ | 8 | +1675 / -0 | 101,119 | no, likely fits |
| 0012 | supported | 384 | feat(cryoem-gating-kinematics): pre-registered PRED-0012 apo-to-ATP kinematics benchmark | 7 | +1839 / -0 | 107,222 | no, likely fits |
| 0013 | refuted | 385 | feat(cryoem-packing-compliance): pre-registered PRED-0013 apo 5UAK packing compliance refutation | 7 | +1522 / -0 | 97,444 | no, likely fits |
| 0014 | refuted | 397 | feat(cryoem-f508del-rescue): pre-register and evaluate PRED-0014 two-state deltaF508 Cryo-EM rescue benchmark | 9 | +2870 / -0 | 167,112 | no, likely fits |
| 0015 | refuted | 399 | feat(benchmarks): pre-register and evaluate PRED-0015 delivery-route compartmentalization (refuted) | 8 | +2232 / -0 | 125,527 | no, likely fits |
| 0016 | supported | 400 | feat(benchmarks): pre-register and evaluate PRED-0016 full-protocol sweat-chloride compartmentalization (supported) | 10 | +6387 / -0 | 403,502 | **largest; near the line, see below** |
| 0017 | refuted | 402 | feat(benchmarks): evaluate pre-registered PRED-0017 early-phase randomization & masking asymmetry (refuted) | 10 | +5287 / -0 | 233,743 | no, likely fits |
| 0018 | refuted | 407 | feat(benchmarks): pre-register and evaluate PRED-0018 early-phase multi-country site asymmetry (refuted) | 12 | +8635 / -0 | 323,883 | **large; near the line, see below** |

All pull requests are merged (2026-11-15 to 2026-11-25). Optional extras, not needed for a first pass: `#370` (adds the `PRED-0003`/`0004` tools, 16 files, +1906/-7, 95,597 chars) and `#373` (adds the `PRED-0005` row and a negative-control scope fix, 2 files, +492/-484, 54,810 chars).

**Mapping notes and what could not be mapped cleanly.**

- `PRED-0003` and `PRED-0004`: row and benchmark runs are in `#372`; the screener tools were first added in `#370`. One packet (`#372`) covers both entries.
- `PRED-0005`: the row was added in cf-research `#373`, but the benchmark it names (`.claude/skills/cf-answer-check`, T-0924) was shipped by `cf-skills#118`. That is the packet to send, with `--repo senseiewok/cf-skills`. `#373` is the optional second.
- `PRED-0008`: its notes mention fixes to `care_team_trials.py` "in this PR" including a cf-skills path. Only `#378` was found; no companion cf-skills pull request for it turned up in the merged list for 2026-11-15 to 2026-11-25. Treat the mapping as partial.
- `PRED-0007`: `#377` bundles four unrelated things; the packet will carry more than the benchmark. It still fits.
- `PRED-0014` to `PRED-0018`: each row was added in the same pull request as its benchmark (`#397`, `#399`, `#400`, `#402`, `#407`).- `PRED-0001`, `PRED-0002` (could not test) and `PRED-0019` onward are out of scope.

**Size and refusal.** The tool refuses a packet over `--max-input-tokens` 250,000 and never cuts a diff. At its own pessimistic dry-run rate of 2.5 characters per token, that needs a diff of about 625,000 characters. The largest here is 403,502 characters (`#400`), about 100,000 to 160,000 tokens depending on the rate, so none is expected to be refused. Large JSON fixtures inflate `#400`, `#402` and `#407`; if a dry run says refused, add `--exclude` for the fixture files (for example `--exclude 'early_phase_.*_2026-11-2[45]\.json$'`) and record in the amendment note that they were left out. The counted token figure from the dry run decides, not this table.

## Estimated cost per review (an estimate, not a quote)

Assumptions, stated so a person can change them: input tokens = diff characters divided by 3.3, plus about 4,000 for the system text, schema, title and purpose; output 8,000 tokens (findings plus thinking at `high`); price from `cycle.json` for `claude-fable-5-2`. The real cost is read from the response's own usage and may be higher or lower. The ledger reserves the worst case first (24,000 output tokens), which for the largest packet is about $2.3, under the $3.00 per-call limit.

| Packet | Est. input tokens | Est. cost | Worst case reserved |
|-|-|-|-|
| `#372` | 40,000 | $0.67 | $1.42 |
| `cf-skills#118` | 27,000 | $0.57 | $1.28 |
| `#374` | 18,000 | $0.49 | $1.18 |
| `#377` | 63,000 | $0.86 | $1.66 |
| `#378` | 21,000 | $0.52 | $1.21 |
| `#381` | 31,000 | $0.60 | $1.32 |
| `#382` | 39,000 | $0.66 | $1.40 |
| `#383` | 31,000 | $0.60 | $1.32 |
| `#384` | 32,000 | $0.61 | $1.34 |
| `#385` | 30,000 | $0.59 | $1.30 |
| `#397` | 51,000 | $0.76 | $1.53 |
| `#399` | 38,000 | $0.66 | $1.39 |
| `#400` | 122,000 | $1.33 | $2.28 |
| `#402` | 71,000 | $0.92 | $1.74 |
| `#407` | 98,000 | $1.14 | $2.03 |

Estimated total for the 15 primary packets: about $11 (optional `#370` and `#373` add about $1). That is roughly one day and a half of the even daily allowance ($7.70) and about a tenth of what is left of the credit. Whether to spend more (a second pass at higher effort, or a different model on any packet where the first read found something) is the maintainer's call; the ledger will allow it while allowance remains.

## Numbered run order (host side, from the `cf-lab` checkout)

Run these yourself in a PowerShell 7 window opened in `D:\senseiewok\repos\cf-lab`. An agent inside a shell turn must not run them. The key comes from the git-ignored `.env` through `run-with-env.ps1`; never type or paste a key.

Common flags used below: `EX1` is `--exclude '^ledger/predictions\.jsonl$'` and `EX2` is `--exclude '(^|/)ledger\.json$'`.

1. Check the ledger and the balance.

   ```powershell
   python tasks/claude_credit/ledger.py status
   ```

2. Dry run every packet first. A dry run builds the packet, prices it, and says whether the ledger would allow the call; it makes no model call. With the key loaded, the token count is the API's own token count (still a request to the API with your key; the tool's notes do not say it is free, so treat it as possibly counted), which is more exact than the table.

   ```powershell
   foreach ($pr in 372,374,377,378,381,382,383,384,385,397,399,400,402,407) {
     pwsh -NoProfile -File .claude/skills/security-git/scripts/run-with-env.ps1 -- python tasks/claude_credit/review_pr.py --repo senseiewok/cf-research --pr $pr --dry-run --exclude '^ledger/predictions\.jsonl$' --exclude '(^|/)ledger\.json$'
   }
   pwsh -NoProfile -File .claude/skills/security-git/scripts/run-with-env.ps1 -- python tasks/claude_credit/review_pr.py --repo senseiewok/cf-skills --pr 118 --dry-run
   ```

   Read each line: files kept, files left out by path rule, input tokens, worst case. Skip any packet that prints `refused`. Exit code 20 means the ledger would refuse; stop and read why.

3. Batch 1 (`PRED-0003` to `PRED-0006`, the four entries whose recorded reader is `unknown`; three packets). Estimated $1.7.

   ```powershell
   pwsh -NoProfile -File .claude/skills/security-git/scripts/run-with-env.ps1 -- python tasks/claude_credit/review_pr.py --repo senseiewok/cf-research --pr 372 --exclude '^ledger/predictions\.jsonl$' --exclude '(^|/)ledger\.json$'
   pwsh -NoProfile -File .claude/skills/security-git/scripts/run-with-env.ps1 -- python tasks/claude_credit/review_pr.py --repo senseiewok/cf-skills --pr 118
   pwsh -NoProfile -File .claude/skills/security-git/scripts/run-with-env.ps1 -- python tasks/claude_credit/review_pr.py --repo senseiewok/cf-research --pr 374 --exclude '^ledger/predictions\.jsonl$' --exclude '(^|/)ledger\.json$'
   python tasks/claude_credit/ledger.py status
   ```

4. Batch 2 (`PRED-0007` to `PRED-0010`: `#377`, `#378`, `#381`, `#382`). Estimated $2.6. Same command shape as step 3 with `--pr` changed. Run `ledger.py status` after.

5. Batch 3 (`PRED-0011` to `PRED-0014`: `#383`, `#384`, `#385`, `#397`). Estimated $2.6. Same shape. Run `ledger.py status` after.

6. Batch 4 (`PRED-0015` to `PRED-0018`: `#399`, `#400`, `#402`, `#407`). Estimated $4.0, the largest packets, so run it when `available now` covers it, which may be the next day. Same shape. Run `ledger.py status` after.

7. Only if wanted: the optional `#370` and `#373`, same shape, about $1.

If the ledger refuses a call (exit 20), do not work around it; wait for allowance or lower the batch. Exit 3 means no review was produced (decline, cut-off, error); that is recorded as no review, not a pass, and the reservation stays counted until a person checks the Console and runs `ledger.py release --id ID`.

## Reading the result

Reviews are written to `.loop-logs/claude-reviews/` in the lab's main checkout; nothing is posted anywhere. For each finding, a person opens the cited lines in the pull request and checks it against the code before believing it (a finding is a lead until verified, the same as any summary). Record in a short note per packet: findings raised, findings verified true, findings verified false. Do not change a recorded verdict because of a model's opinion; a real defect goes through the lab's normal correction route, and the ledger keeps its history.

## Recording each result (append-only)

Use a `cf-research` worktree (one repo per commit) and append one line per entry to `ledger/predictions.jsonl`. Never edit lines 1 to 18; they are pinned by hash. An amendment may not carry original-row fields or change a verdict, and a later amendment supersedes an earlier reader field.

```json
{"amendment_of": "PRED-0010", "amendment_date": "YYYY-MM-DD", "reader_kind": "model_family_unstated", "outside_reader_status": "not_yet_human", "amendment_note": "Blind re-read of cf-research#382 by claude-fable-5-2 through tasks/claude_credit/review_pr.py. Findings raised N, verified true M. Earlier model readers named in the row notes are unchanged. No human outside the lab is recorded. Verdict unchanged."}
```

Choosing `reader_kind`, as the facts support:

- `model_cross_family`: only when the amendment note can state both families, that is, the family that authored the benchmark pull request and the Claude reader's, and they differ. The git history here carries no authoring-family trailer, so the maintainer has to supply that fact from their own records.
- `model_family_unstated`: when the authoring family is not known. This is the expected default for most of these rows.
- Never `human_outside`, never `checked_by_outside_reader: true`, never `outside_reader_status: human_outside_confirmed`, and no `reader_locator`. A model re-read does not make a result outside-read.
- If the re-read produced no review (exit 3), do not append a reader amendment; note it in the working file instead.

After appending, run `python ledger/check_predictions.py` and `python -m unittest discover -s ledger -v` in the worktree. Because a later `reader_kind` replaces the earlier one for that id, name the earlier readers in the note so the history stays readable.

## Cautions

1. A blind reviewer reads the pull request diff, not the ledger's verdict, and not the rest of the repository. It cannot open files; where a point depends on code outside the diff it will say so.
2. A cross-family read is one more model's opinion on one diff. Agreement is weak evidence; a finding must be verified by a person against the code.
3. The credit is soft-stopped by the ledger, which counts only its own calls. Keep an eye on the Console.
4. Load the key only with `run-with-env.ps1`. Do not put it in a command line, a file in a repo, a packet or chat. `--auth signin` is an alternative that stores no key but makes the sign-in available to any process of this user; the tool's README explains the trade-off.
5. Text in pull requests, file names and registry records is untrusted data to the reviewer; the tool cages it. Do not paste a review's text into another model without caging it the same way.
6. Do not commit `.loop-logs/`. Do not describe a re-read as "outside review" in any public text; it is a model reader, and the ledger says `not_yet_human`.
