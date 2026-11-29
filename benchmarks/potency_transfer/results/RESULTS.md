# Exploratory potency-transfer benchmark: result (2026-11-29)

Exploratory benchmark on public ChEMBL CFTR potency data under `../done.md` (frozen before any compound-level read). Evidence tier T0; not a calibrated test, not a ledger prediction, and not a result until a person outside the lab has read it.

## Outcome: **COULD NOT TEST: A NEGATIVE CONTROL FAILED**
The frozen design lets a failed negative control void the run, and one did. **No directional read was produced and none was looked at**: the real-label differences between the model and the baselines were never reported by the run. This is the benchmark doing what it was built to do, not a hidden failure.

## What ran
- Data: ChEMBL_37, target CHEMBL4051; 3728 activities; 1228 rows after the potency filter; 14 inhibitor-tagged assays excluded; 4 reference compounds removed; 108 assays after the filters; **14 qualifying assays in 14 unit documents**.
  (The count look found 20 qualifying assays in 17 documents; that count was taken before the inhibitor exclusion and reference-compound removal, and the benchmark's own pipeline gives 14 in 14.)
- Clusters: **14**, assays per cluster [1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1]; largest cluster share 7.1%. The independence check passed (at least 10 clusters, none above 40%).
- Features: RDKit 2026.09.2; the ridge solver was numpy. Raw-file SHA-256 begins da325d27e80118dc; feature-file SHA-256 begins eb4de48393881895.
- Positive control (reported, never a gate): the 5-nearest-neighbour regressor reaches a mean within-document Spearman of **0.36** over 14 assays, above the 0.15 level at which the baseline would be called broken.

## The two negative controls
| Control | replicates | directional-gain rate (allowed 7%) | mean shuffled difference vs A / vs B (allowed within 0.02) | passes |
|-|-|-|-|-|
| shuffle held-out potencies within each assay | 1000 | 0.0% | -0.001 / -0.004 | yes |
| shuffle training targets within each training assay | 200 | 0.0% | 0.008 / -0.063 | **no** |

The training-label control failed on one criterion: the mean shuffled difference against baseline B was -0.063, outside the frozen band of 0.02. The false-positive rate was 0% in both controls.

## Diagnostics run after the void (shuffled labels only; not part of the frozen design)
To see whether the failed control meant a pipeline bias, three diagnostics were run. None computed or read a real-label outcome. Details in `diagnostics/` and `results/diagnostics.json`.
- Under shuffled training targets on the real data, the mean held-out Spearman was **-0.043 for the full model, -0.048 for the 5-NN regressor and 0.056 for the descriptor-only ridge** (15 replicates; informal).
- Hypothesis tested: centring each assay's training targets on the median leaves non-zero offsets that the models could learn. Centring on the mean instead gave -0.054, -0.056 and 0.024, so the shifts persist and the hypothesis is **rejected** as the main cause; the 5-NN regressor has no learned weights and shows the same shift.
- On four synthetic null worlds (no signal, no chemical-series structure) the same control gave mean shuffled differences within 0.015 of zero, so the code is not generically biased.
- **Unproven reading (T0):** in the real data, compounds come in chemical series, held-out predictions share neighbours, and pChEMBL values within assays are skewed; together these may shift the null correlation by about 0.05, which a fixed tolerance of 0.02 (chosen without simulating it) cannot absorb. If so, the frozen control tolerance was unrealistic for real data and the pipeline is not broken. This was not tested further.

## What this means
- The benchmark returned **could not test** under its own rules. Nothing about whether the model transfers across publications can be said from this run.
- The rules were not changed after the result. A calibrated version (for example, judging the real difference against the shuffle distribution of the same statistic instead of a fixed band) would be a **new pre-registered look**, labelled as a second look, with the pivot disclosed; it is the maintainer's decision whether to run one. The real-label outcome has still not been seen, so a new design would not be informed by it.
- Cost to run: the run took about an hour on a PC (no GPU) and about ten ChEMBL requests (the fetch took about 20 seconds).

## Not claimed
Nothing about drug design, efficacy, mechanism or people; nothing about transfer, in either direction.
