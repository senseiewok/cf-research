# Done file: mucus track mode classifier and crossing fraction (T-0961, stage 1)

Written 2026-11-28 BEFORE the first test run. The thresholds below were fixed here and not edited after a run, except the shuffled-label control, which was amended once after the first run (see Results). Stage 1 is simulation only: no external data is admitted or read.

## Question

Can a small, readable, feature-based classifier recover the known motion mode (Brownian, hopping, sub-diffusive) of simulated 2D tracks that carry localisation error and drift, and does a crossing fraction computed from the same simulator fall as a model setting for mucus solids rises?

## Prediction

1. Held-out three-class mode recovery by a nearest-centroid rule on three features (MSD exponent, non-Gaussianity, straightness) is above **0.80** (chance is 0.333).
2. A control that trains on shuffled mode labels does not classify: held-out accuracy under shuffled labels is below **0.50**, and at least 0.25 below the true-label accuracy. (As first written; amended after the run, see Results. The amended control is a sanity floor, not a strong control.)
3. The crossing fraction (share of particles whose observed track reaches 2.0 um from its start within 10.0 s) is non-increasing as the solids model setting rises from 1.5% to 10.0%, and strictly lower at 10.0% than at 1.5%, for every mode. With the solids coefficient set to zero the fraction stays flat (negative control).
4. A planted defect is caught: a classifier trained on tracks whose mode labels were swapped fails the recovery audit against true labels.

## Refutation conditions

The prediction is refuted if any of these occurs:

- held-out mode recovery is at or below **0.80**;
- shuffled labels still classify (held-out accuracy at or above 0.50, or within 0.25 of the true-label accuracy);
- the crossing fraction does not fall as solids rise (any increase between adjacent solids levels, or no net fall) for any mode;
- the zero-coefficient control is not flat, or the planted label swap is not caught.

## Pass thresholds

| Check | Pass |
|-|-|
| Mode recovery, held-out | > 0.80 |
| Shuffled-label control | < 0.50 and at least 0.25 below true-label accuracy (as first written; amended after the run, see Results) |
| Crossing fraction vs solids | non-increasing over 1.5, 2.0, 3.0, 5.0, 7.5, 10.0 percent; net fall; all three modes |
| Zero-coefficient control | flat |
| Planted label swap | audit fails (accuracy at or below 0.80 against true labels) |

## Model settings (settings, not measurements)

Every parameter in `mucus_tracks.py` is a model setting chosen by us for the simulation. None is a measurement. The solids model is: effective diffusivity D_eff = D0 * exp(-K * (w - w_ref)), with D0 = 0.50 um^2/s at w_ref = 2.0 percent solids and K = 0.35 per percent, a deliberately simple obstruction setting in which higher solids lower the diffusivity. The solids range 1.5 to 10.0 percent follows the convention of `tools/discovery/mucus_rheology.py`. Whether any published figure is comparable is not claimed here.

## Honest limits

- Simulation only. No data admitted. Nothing here is a measurement of mucus.
- Vitreous and tissue matrix are not airway mucus; charge binding in mucus is glycan-specific; ex vivo mucus is processed.
- Recovering simulated modes shows the classifier can separate the simulator's own modes. It does not show that real tracks fall into these classes, and does not show a prediction of delivery in a person.
- The obstruction model is one assumed form; a pass does not choose it over other forms.
- Monotonicity of the crossing fraction in solids follows from the assumed exponential form and common random numbers. Its pass is a code check, not evidence about mucus. The reversed-model test shows the check can fail.
- The crossing fraction is a model output, not a delivery efficiency and not a measurement.
- The shuffled-label controls are sanity floors: for a balanced three-class set a shuffled-label or permutation null sits near one third by construction, so passing them adds little beyond the mean check, and the 0.50 bar for the mean was set after the first run.
- Stage 2 (an AAV vector against a size-matched inert particle) needs a person to admit a track dataset first and is not started.

## Results

Recorded after the run, below the line. The thresholds above were not changed.

---

Run 2026-11-28, simulation only, seeds fixed in the tests (train 101, test 202, 150 tracks per mode).

- Mode recovery, held-out: 0.933 against the pre-stated 0.80. Pass.
- Planted label swap: 0.293 against true labels, audit fails as intended. Pass (defect caught).
- Crossing fraction at 1.5, 2.0, 3.0, 5.0, 7.5, 10.0 percent solids (model setting): Brownian 0.998, 0.993, 0.975, 0.795, 0.407, 0.065; hopping 0.995, 0.995, 0.995, 0.983, 0.860, 0.525; sub-diffusive 0.815, 0.733, 0.510, 0.092, 0.000, 0.000. Non-increasing and net fall in every mode. Pass. Zero-coefficient control flat. Pass. A reversed model (solids raise diffusivity) is caught.
- Shuffled-label control as written above (one draw, scored against true test labels): REFUTED as a wording. Over 20 draws, accuracy ranged 0.029 to 0.833, mean 0.356, and 7 of 20 draws were 0.50 or more. Cause: an arbitrary label-to-centroid mapping can line up with real clusters by chance, so one draw is not a chance baseline. The first draw tried (seed 5) gave 0.040 and the next draws showed the problem.
- Amendment made after the run, with the reason above, and not hidden: the control now scores (a) the mean over 20 draws, below 0.50 (0.356), and (b) the permutation null, in which test labels are shuffled too, with every draw below 0.50 and at least 0.25 below the true-label accuracy (null mean 0.338, max 0.373, against 0.933). Both pass. The recovery threshold 0.80 and the other thresholds were not changed. The amended control was chosen after seeing the failure, so it is a corrected test, not an independent confirmation.
- Not shown: anything about real mucus, real tracks, or delivery in a person.
