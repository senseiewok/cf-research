# Done file: worst-case false-alarm search (T-0964, step 2)

Written 2026-11-28 BEFORE any simulation in this folder was run. Tier of everything produced: simulation output, T0, not read by an outside reader. Nothing here is a result.

## Question

Can a reversible gating scheme inside a stated CFTR-like parameter box fool the calibrated whole-sample CV^2 screen (rejecting "positive mixture of exponentials" when the truth is a reversible scheme)?

## Prediction (fixed now)

**P1.** For no reversible scheme in the box below does the false-alarm rate exceed **2%** at nominal 1%, over **20,000 draws** per (scheme, cell). Cells in scope for P1: one channel; two or three channels analysed with the "union" rule. **Refuted by a single (scheme, cell) in scope whose rate over 20,000 draws is above 2%.** Rates are reported with Wilson 95% intervals; a point estimate above 2% refutes, and I will say separately whether the interval's lower bound is also above 2%.

**P2 (sub-prediction, from the spec).** A "non-overlapping-bursts-only" rule in 2 or 3 channel patches exceeds 2% for at least one scheme in the box. Refuted if none does.

The threshold is the package's T-0923 calibrated threshold (see "Statistic and threshold"). The uncalibrated single-exponential threshold is reported beside it, for information only.

## Statistic and threshold (reused, not rewritten)

- Statistic: `CV^2` of adjusted burst durations, `benchmark/whole_sample/run_on_patches.py` (`cv2`, `adjust`, `Null`), one-sided, alpha 0.01, `n = 100` adjusted bursts per patch (plan: 100 or more bursts per patch).
- Adjustment: bursts shorter than the dead time are discarded and the dead time is subtracted (plan step 2); no frame grid.
- Calibrated threshold: `Null.draws(n=100, dead_time=t_res, filter_cutoff=0.36/t_res, burst_criterion=t_crit, mean_duration=...)`, 1% quantile of its 20,000 draws. The filter cut-off is set to the plan default `0.36/t_res`, so the calibration's effective dead time equals `t_res`.
- **Departure, stated now:** the calibrated null depends on the patch's mean duration. Recomputing it for each of 20,000 draws is not affordable, so the threshold is computed once per (scheme, cell), with `mean_duration` set to the mean of the adjusted burst durations over that cell's draws. An analyst would use each patch's own mean. The effect of this choice is not measured.

## Parameter box (fixed before the search)

Sources were read with the Scite full-text tool and the DOIs verified with `verify_papers` on 2026-11-28.

| Quantity | Box | Source and what it says |
| :--- | :--- | :--- |
| Mean detected burst duration (scheme level) | 0.15 to 1.0 s | Wild-type mean open burst 0.43 +/- 0.02 s, "less than 0.5 s" (Vergani et al. 2005, Nature, DOI 10.1038/nature03313, verified). Phosphorylation changes mean burst about 2-fold (DOI 10.1073/pnas.0911061107, verified). Box brackets both. |
| Mean interburst gap (scheme level) | 0.5 to 10 s | Wild type 2.29 +/- 0.46 s (10.1038/nature03313); about 1 s (10.1073/pnas.0911061107). |
| Flicker (intraburst) closure mean sojourn | 1 to 30 ms, one or two flicker states, each attached to an open state | "intraburst" closures about 10 ms (10.1073/pnas.0911061107). |
| Flicker occupancy ratio pi_F/pi_O | 0.003 to 0.3 (log-uniform) | Not published here; chosen wide enough to give zero to several flickers per burst. Unsourced choice. |
| Dead time t_res (imposed on events, and used in the screen) | 1.8 to 6.0 ms | Filter dead time 1.8 ms and lower cut t_low 6 ms (10.1073/pnas.0911061107). |
| Critical closed time t_crit | 20 to 200 ms | Derived, not a published value: it lies between the roughly 10 ms and roughly 1 s closure populations. Unsourced choice. |
| Channels in the patch | 1, 2 or 3, independent and identical | Task spec. |
| Burst merging across channels | rule "union": overlapping bursts of different channels are merged into one episode; rule "nonoverlap": keep only bursts that overlap no burst of another channel | "nonoverlap" is the spec's sub-prediction rule. |
| Scheme family | Reversible Markov: closed C, optional closed C2 in series, open O1, optional open O2, optional loop edge C-O2, one or two flicker closed states; every rate pair satisfies detailed balance by construction (rates `v*sqrt(pi_j/pi_i)`, flicker edges from the ratio above). | Task spec ("reversible schemes"). |
| Core-state weights, core edge speeds | log10 pi in [-2, 2], log10 v in [-1, 1] before rescaling; all core rates are then rescaled by one factor so the detected mean burst hits a target drawn log-uniform in the burst range above | Search space, not data. |
| Acceptance | After rescaling, a scheme is kept only if its pilot mean burst is within 15% of target and its mean interburst gap is in the box | Rejection sampling. |
| Missed events | Sequential rule: a run shorter than t_res is absorbed into the current event together with the following run. Open runs and closed runs alike. | Standard approach, implemented here and unit-tested against a scalar reference. |
| Burst | Openings joined by closures shorter than t_crit; duration = first opening start to last opening end (includes flickers). First burst of each channel skipped (start-up). | As in the plan's burst definition. |

Not in the box (named so nobody assumes it was tested): analyst mis-stating t_res, serial correlation between bursts, rundown, filter shape beyond the dead-time rule, a frame grid, noise, more than 3 channels, N other than 100, and any non-reversible scheme except the planted defect.

## Fixed run settings

- Seed: `20261128`, per-scheme generators `default_rng([20261128, scheme_id, phase])`.
- Screening: 300 random schemes at 3,000 draws per cell; the top 20 by their worst in-scope cell, plus hill-climbed variants (5 starts, 3 rounds, 8 neighbours, continuous parameters only, perturbed inside the box), are then re-run at **20,000 draws per cell** with new seeds. Reported 20,000-draw numbers are for those confirmation runs; the maximum over schemes is still a selected maximum, and I will say so.
- Cells per scheme: `n1`, `n2_union`, `n2_nonoverlap`, `n3_union`, `n3_nonoverlap`.
- A patch with fewer than 100 retained adjusted bursts after the rule is counted as "short" and left out of the rate; a cell where more than 10% of patches are short is reported as not evaluable.
- Planted defect: a cyclic, non-reversible scheme (C to O1 to O2 to C, unidirectional) must be flagged by the detailed-balance check and must be rejected at a high rate by the screen.

## Amendment 1 (2026-11-28, before the search was run; the parameter box above is unchanged)

A plumbing-only smoke run (6 schemes, 200 draws; its false-alarm numbers were not used to change anything) exposed a cost problem: some candidate schemes were so fast that one pilot would take hours. Added, as simulation-budget rules and not box changes: the rate-rescaling factor is clamped to 1e-3 to 1e3; a candidate whose pilot needs more than 60,000 Gillespie steps, or whose evaluation would need more than 75,000 steps (half of the 150,000-step cap in `sim.py`), is rejected as "unaffordable". This excludes very fast schemes from the search, which is a **limit on the search space**: those schemes were not tested. This amendment originally said rejection reasons are counted in the output; that was wrong. The code keeps its rejection reasons only when all 40 tries for a scheme fail, so the number of unaffordable candidates drawn and discarded was not kept, and a reader cannot see how much of the box was excluded (corrected on review, 2026-11-28). Nothing else was changed.

## What would change my mind

P1 is refuted by any in-scope cell above 2% at 20,000 draws. A refutation would mean the calibrated threshold (not the idea) cannot be trusted for instrument pipelines inside this box, and the pre-registration (T-0938) should wait. A confirmation means only: no such scheme was found by this random-plus-local search at N = 100 over this box. It is not a bound for all schemes.

## Ledger

Not written to `ledger/predictions.jsonl` by this worker (the maintainer's file, outside my folder).

## Run record (appended after the run; nothing above was edited except Amendment 1, added before the run)

Label: simulation output, T0, not read by an outside reader. Not a result. Raw numbers: `search_output.json` (seed 20261128; run `python tools/curvature-screen/benchmark/worst_case/search.py`, about 10 minutes on 30 processes).

- Screen: 300 schemes accepted into the box, 3,000 draws per cell. Confirmation at 20,000 draws per cell: the top 20 by in-scope worst plus the top 20 by nonoverlap worst (38 distinct schemes after overlap) and 5 hill-climbed schemes, 43 scheme runs, 5 cells each.
- **P1 held in this search, inside this box and for this search only.** Highest in-scope false-alarm rate over 20,000 draws: 1.145% (scheme 57, one channel; Wilson 95% 1.007% to 1.302%). In the worst case the rate is slightly above the nominal 1%; "held" means it stayed under the pre-chosen 2% tolerance, not that it equals nominal. No in-scope cell was above 2%. This does not show the screen is safe. In-scope cells with more than one channel (union rule) were at or below 1.03% and mostly far below nominal (mean CV^2 above 1).
- **P2 was not borne out in this search.** The prediction that a nonoverlap rule would exceed 2% was refuted by the search; this is a statement about the prediction, and it says nothing about real CFTR recordings. The nonoverlap rule in 2 and 3 channels never exceeded 2%: highest 1.23% (scheme 1017, 2 channels; Wilson 95% 1.086% to 1.392%). One 3-channel nonoverlap cell (scheme 75) was not evaluable (5,114 of 20,000 patches had fewer than 100 retained bursts).
- The hill climb raised screening scores to 1.0 to 1.7% at 3,000 draws; at 20,000 fresh draws those schemes fell back to at most 1.23%, which is selection inflation in the screen, not a real rate.
- The uncalibrated exponential threshold gave at most 1.13% in any confirmed cell; the calibrated one at most 1.23%. The lowest mean CV^2 in any confirmed cell was 0.988.
- Planted defect: the cyclic non-reversible scheme is flagged by the detailed-balance check and is rejected at above 50% in the unit test (see `test_worst_case.py`).
- Not tested by the unit tests: the calibrated threshold and the Wilson interval are not checked against a known value. The full output file `search_output.json` (about 538 KB) sits in this folder and is kept for reproducibility.
- Limits that matter: N = 100 only; random plus local search is not a bound over all schemes; very fast schemes were excluded as unaffordable (Amendment 1); the threshold uses each cell's mean duration, not each patch's; analyst resolution is assumed correct; bursts are assigned to channels exactly in the multi-channel rules (a real analyst cannot do this). A hypothesis, not tested here, for why nonoverlap did not fail: removing bursts with a probability that falls off exponentially with their length tilts a mixture of exponentials into another mixture of exponentials.
