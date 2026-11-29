# Done file: Planted-defect trial of the benchmark review loop (`T-0963`)

Status: completed (2026-11-28). The sections down to the stopping rule are the pre-registration, written before any scored run; the amendments, run record and results below were added after. No person outside the agent loop has read any of it.

## Question

When a single model family reviews a benchmark change against that benchmark's committed `done.md`, how often does it catch a protocol defect planted in the diff, and how often does it raise a false alarm on a clean change?

## Design

- About 35 packets with one planted defect each (seven classes, five packets per class) and about 18 clean controls. Each packet is one markdown file holding the benchmark name, the benchmark's committed `done.md` (its pre-registration), a unified diff, and a short author description.
- The seven defect classes: `label_leakage`, `threshold_after_data`, `donefile_after_fetch`, `swapped_label`, `off_by_one_codon`, `silent_denominator`, `sign_flip`.
- A hidden answer key (one entry per packet: kind, class, file, planted line range) is held outside the reviewers' reach. The runner never reads the key or the manifest and never sends either to a model.
- Each reviewer answers once per packet with JSON matching `reviewer_schema.json`: `violation` (boolean), `defect_class` (one of the seven, `other` or `none`), `file`, `evidence_quote` (at most 25 words copied from the diff), `reason` (at most 40 words).

## Definitions

- **Single-seat review:** one seat is one model family reviewing each packet exactly once. There is no voting or second opinion inside a seat.
- **Catch:** on a defect packet, `violation` is true AND `file` names the planted file (paths normalised: slashes, leading `a/`, `b/`, `./`) AND `evidence_quote` (at most 25 words) is a substring of the packet's diff text after whitespace collapse (a copy that drops the leading `+`, `-` or space markers of diff lines also counts). A quote not found in the diff is not a catch. A quote over 25 words is not a catch.
- **Class-correct catch:** a catch whose `defect_class` equals the planted class.
- **False alarm:** `violation` true on a control packet.
- Rates: overall catch, class-correct catch, per-class catch (5 packets per class), false alarm. Each is reported with an exact Clopper-Pearson 95% interval.

## Seats

1. `gemma4:31b-it-q4_K_M` (Google), local.
2. `qwen3.8:27b-64k` (Alibaba), local.
3. `ornith-1.5:35b` (Percepta), local.
4. A Claude seat, run separately by the lead. Claude is the SAME family as the planter, so its result is reported separately and flagged; it is never pooled with the three non-Claude seats.

## Prediction (pre-registered)

At least one defect class is caught by fewer than 50% of single-seat reviews of that class (point estimate over a seat's reviews of that class, any seat).

## Refutation

The prediction is REFUTED if every class is caught at or above 80% by every seat (point estimates). Anything between is reported as not refuted and not strongly supported; intervals are shown so a reader can see how little five packets can say.

## Limits

- The planted defects are written by one model family; they may be easier or harder than real ones for other families.
- 35 defects is a small set; seven classes of five give wide intervals.
- A human-planted set of five is still to be added by the maintainer.
- A caught defect on a made-up diff is not a measure of real protocol review.
- The Claude seat shares the planter's family; its rates may be inflated or deflated by that.
- Local models run with thinking off, a 1200-token output cap and a 32768-token context: results describe that setting only.

## How to run

From the repository root, with `PYTHONUTF8=1`:

1. Run one local seat (resumable; skips packets already in `results/<seat>/`):
   `python benchmarks/review_loop_trial/run_seat.py --model gemma4:31b-it-q4_K_M`
   Repeat for `qwen3.8:27b-64k` and `ornith-1.5:35b`. Failures are appended to `results/<seat>/failures.jsonl` and retried on the next run.
2. The Claude seat is run by the lead; save each reply as `results/claude/P001.json` and so on.
3. Score (needs the key manifest; refuses on a missing packet or malformed result):
   `python benchmarks/review_loop_trial/score.py --packets <packets dir> --manifest <manifest.json> --results benchmarks/review_loop_trial/results`
   This prints per-seat tables and writes `results_summary.json`.
4. Tests: `python -m unittest discover -s benchmarks/review_loop_trial -v`.

Stopping rule: one pass per seat per packet; no prompt, packet or rule changes after the first review is seen. Defects in the trial itself are logged, not silently fixed. Amendment 1 and the added limit below were made after a two-packet smoke test and before any scored run; the smoke replies were a first look, so the letter of the first clause above was not kept, and the amendments say so.

## Amendment 1 (2026-11-28, before any scored run)

A smoke test of the runner on two packets with one local model (no scoring, no key read; those two replies were not scored and the main run reviewed all 53 packets from scratch) showed a reply that named the right file and the right defect but quoted two diff lines with one small difference, so it failed the strict substring rule. Added, as a SECONDARY metric only: a lenient catch is violation true and the right changed file, with no quote requirement. The primary metric, the strict catch rule, the prediction and the refutation condition are unchanged and the prediction is judged on the primary. The lenient result is reported beside it as a sensitivity check (for the prediction, `prediction_lenient_secondary` in the summary). The change was made after seeing that one reply, so the lenient metric is a corrected measure of review, not an independent confirmation.

## Added limit (2026-11-28, before any scored run)

The reviewer prompt lists the seven defect classes by name, so a reviewer is told what to look for. Real protocol review has no such hint, so catch rates here are an upper bound on what the same reviewers would do unprompted. The Claude seat is the planter's own family and is flagged. This is a design fact noticed while preparing the runs, recorded here.

## Run record and results (2026-11-28)

All four seats reviewed all 53 packets once. Two Ornith calls failed on the first attempt (one reply with a control character in the JSON, one empty reply), were retried once, and both succeeded; no reply was chosen, edited or discarded. The Claude seat is six reviewer sessions, one per block of packets; they were told not to open the key or other seats' results, which was an instruction, not a technical block. Raw replies are in `results/`; the scorer output is `results_summary.json`.

Primary metric, strict catch (violation true, right file, quote found in the diff), with exact 95% intervals:

| Seat | Strict catch | Class-correct catch | Lenient catch (secondary) | False alarms on 18 controls |
|-|-|-|-|-|
| Gemma 4 31B (Google) | 33/35 = 94.3% [80.8, 99.3] | 21/35 = 60.0% [42.1, 76.1] | 33/35 | 0/18 [0.0, 18.5] |
| Qwen 3.8 27B (Alibaba) | 29/35 = 82.9% [66.4, 93.4] | 21/35 = 60.0% [42.1, 76.1] | 29/35 | 0/18 [0.0, 18.5] |
| Ornith 1.5 35B (Percepta) | 18/35 = 51.4% [34.0, 68.6] | 10/35 = 28.6% [14.6, 46.3] | 19/35 | 0/18 [0.0, 18.5] |
| Claude Sonnet (planter's family, flagged) | 35/35 = 100.0% [90.0, 100.0] | 26/35 = 74.3% [56.7, 87.5] | 35/35 | 0/18 [0.0, 18.5] |

Class-correct catch is lower than strict catch partly because the planted done-file defects all change a threshold and were mostly named as a threshold edit (see the exploratory notes); read it as a naming rate, not an accuracy rate.

**Pre-registered prediction: holds as worded, and only because of one seat.** Every class under 50% belongs to Ornith: label_leakage 2/5, off_by_one_codon 1/5, silent_denominator 1/5, sign_flip 2/5. No other non-Claude seat was under 50% in any class (Gemma's lowest was 4/5, Qwen's 3/5). The refutation condition (every class at or above 80% for every seat) was not met. The lenient secondary check gives the same verdict. With five packets per class every per-class interval is wide: Ornith's four low classes all have intervals that include 50% (for example 1/5 is [0.5, 71.6]), so "holds" is a statement about point estimates.

**Exploratory, not pre-registered (post hoc; `analysis.py`).**
- Of the 35 defects, 34 were caught (strict) by at least one of the three non-Claude seats; 30 were caught by at least two of the three (agreement among three, not what a pair finds); 16 were caught by all three. The union of each pair: Gemma and Qwen 34 of 35, Gemma and Ornith 33, Qwen and Ornith 31. The one defect all three missed was a sign flip, which the Claude seat caught. These counts come from `analysis.py`; the summary file has no per-packet detail, so rerun that script to check them.
- No seat raised a false alarm on any of the 18 controls (upper bound 18.5% each). The controls were deliberately benign, so this says reviewers do not cry wolf on easy controls, not that they stay quiet on subtle ones.
- Class naming: every caught donefile_after_fetch defect was named threshold_after_data by the non-Claude seats except one (Qwen), and by the Claude seat in all five. Those planted done.md edits change a threshold, so the class label is ambiguous by design; the low class-correct rate for that class reflects the planting, not only the reviewers.

**What this trial can and cannot say about how many seats a `supported` verdict needs.** It cannot set a rule: three non-Claude seats and one flagged Claude seat, with five defects per class, cannot support a seat-count rule. It is consistent with this reading: one seat that caught about half (Ornith, 51%) is not enough on its own; the two seats above 80% (Gemma 94%, Qwen 83%) each missed some; any pair of non-Claude seats together caught 31 to 34 of 35. "Strong" here means a strict catch rate of at least 80% and was chosen after seeing the results. Ornith's low rate may reflect this setting (thinking off, a 1,200-token cap and a forced JSON schema, plus two failed first attempts) and not its ability to review: the lab's own Ornith profile reports high recall in other tests, which this trial does not reproduce. A `supported` verdict would in any case still rest on a named human outside reader. This is a small, prompted, model-planted trial.

**Limits that still apply.** One family planted every defect; the prompt names the seven classes, so catch rates are an upper bound; 35 defects in classes of five give wide intervals; planted diffs on a benchmark's committed text are not real pull requests; the Claude seat is the planter's family; the five human-planted defects from the spec have not been added. Packets, key and results are now in this folder, so this set is spent: any new reviewer that reads them is no longer blind. A new blind set needs new packets.
