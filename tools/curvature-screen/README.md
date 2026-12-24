# tools/curvature-screen

A check on whether independent exponential decays can explain a decay curve or a list of event durations.

> **Status, 2026-12-24: the original three-reading test is retired.** On the same simulated data a standard likelihood fit detected a two-step process at least as often in every relay setting tried, and usually far more often. Use `decay_check.py`, which is that standard fit. The older code stays as a record and a teaching picture.

**Not medical advice.** No CFTR recording and no patient data have been analyzed, and every CFTR result here is a simulation.

## Use this

```bash
python decay_check.py --durations times.csv --start 0.1      # one duration per row; --start is the known dead time
python decay_check.py --durations frames.csv --grid 0.02      # times rounded or counted in frames
python decay_check.py --counts bins.csv --flat-background    # bin_start,bin_end,count
```

It compares the best mixture of decays with the best two-step relay, with bootstrap p-values. The method is textbook likelihood fitting. Groups that fit dwell times for a living already have fuller software for it, with missed-event correction; this is a small check, not a replacement.

## A positive result can be the instrument

Common faults make a plain single decay look like a relay, and the better the test, the more easily they fool it. Rejections at the 1% level, out of 400 simulated runs of the likelihood check and 4,000 of the others (`benchmark/head_to_head.py`):

| Simulated events | Events | Likelihood check | CV² | Three readings, best window |
| :--- | ---: | ---: | ---: | ---: |
| single decay | 300 | 0.2% | 1.4% | 1.3% |
| mixture of two decays | 300 | 0.0% | 0.0% | 0.8% |
| relay, ratio 1.5 | 300 | 100% | 100% | 66% |
| relay, ratio 3 | 300 | 100% | 97% | 48% |
| relay, ratio 10 | 300 | 74% | 26% | 15% |
| **Fault:** short events missed | 300 | 94% | 29% | 31% |
| **Fault:** slow turn-on | 300 | 69% | 24% | 13% |
| single decay | 1,000 | 0.8% | 0.9% | 1.2% |
| mixture of two decays | 1,000 | 0.0% | 0.0% | 0.6% |
| relay, ratio 1.5 | 1,000 | 100% | 100% | 100% |
| relay, ratio 3 | 1,000 | 100% | 100% | 96% |
| relay, ratio 10 | 1,000 | 100% | 74% | 51% |
| **Fault:** short events missed | 1,000 | 100% | 79% | 83% |
| **Fault:** slow turn-on | 1,000 | 100% | 65% | 49% |

The single-decay and mixture rows are correct nulls and should sit near or below 1%. The fault rows are false alarms. The three-reading column had its window picked with hindsight, in its favor. Relay ratio means how much slower one step is than the other. The likelihood check ran here with 199 bootstrap draws; its default is 999. The JSON file also holds the 100-event and three-step rows.

**Rounded times are a fault too.** A review of this check found that a plain decay counted in whole frames was called a relay in up to 99.9% of runs. The check now refuses times that repeat a lot unless you give the step with `--grid`. With it, false alarms were at or below 1% in six rounded or frame-counted cases at 300, 1,000 and 10,000 events (400 runs each). For `--counts`, make every bin the same whole number of clock steps. A rising background also fooled the background-cancelling version of the three-reading test, and it can fool `--flat-background` when the rise is large.

If the dead time is known, pass it as `--start`; a clean cut repairs that fault. Nothing computed from the curve alone can repair an unknown one. That takes a control measurement.

## Two tries on public physics data

- **B mesons** (printed table, [Belle, arXiv:quant-ph/0702267](https://arxiv.org/abs/quant-ph/0702267)): independent decays are ruled out, as the long-established oscillation requires. Belle's own analysis is stronger, and our method was chosen after seeing the table.
- **D0 mesons** ([CERN Open Data record 401](https://opendata.cern.ch/record/401), LHCb, CC0): the plan was fixed first. The three-reading test gave 2.5 sigma where 3 was required, a **miss**. A plain lifetime fit on the same events was about 5 sigma from the known lifetime. The file has 91,583 rows where the record page lists 53,948 events; we do not know why. Statistical errors only.

Both are known physics and neither is a finding.

## The original package

What follows describes the package released on 2026-11-14. The folder holds:

- two closed-form estimators of `W = y1*y3 - y2^2`. Any positive mixture of independent decays gives `W >= 0`; a significant negative `W` rules out that mixture *or* a clean instrument, and a non-negative `W` shows nothing;
- a whole-sample variability check for event lists (`CV²`), and a likelihood comparator beside it;
- runs on seven public experimental datasets, with control analyses. Four results are weak or unsupported: the `RED_DA` onset sign, the XPCS short-lag dome, the ATP-analog values and the dark-tile control;
- simulations of how many CFTR bursts each test would need under a stated two-step gating model.

No single ingredient is new. The briefing lists the prior work for each one.

## Read first

| File | What it is |
| :--- | :--- |
| [`BRIEFING.md`](BRIEFING.md) | The full note: claims, results, limits, prior work. Also as [PDF](Curvature_Sign_Screening_Briefing_V6_2026-11-13.pdf). |
| [`specs/CFTR_DATA_REQUEST_AND_ANALYSIS_PLAN.md`](specs/CFTR_DATA_REQUEST_AND_ANALYSIS_PLAN.md) | What data a CFTR test needs, and the analysis fixed before any recording is seen. |
| [`specs/WHOLE_SAMPLE_METHODS_NOTE.md`](specs/WHOLE_SAMPLE_METHODS_NOTE.md) | The whole-sample variability check, step by step. |
| [`specs/CFTR_RETROSPECTIVE_BENCHMARK_PROTOCOL.md`](specs/CFTR_RETROSPECTIVE_BENCHMARK_PROTOCOL.md) | Draft protocol for the three-bin and current-noise statistics. Not frozen. |

## Older burst-table pipeline

The 2026-11-14 release invited laboratories to share CFTR burst tables. That request is withdrawn: standard dwell-time software already does this job better.

`benchmark/whole_sample/run_on_patches.py` applies all steps of `specs/CFTR_DATA_REQUEST_AND_ANALYSIS_PLAN.md` to a patch burst table without sending data anywhere: step 1 one-active-channel verification (`n_channels`/`active_channels` and `--metadata`) and unstable-patch exclusion, step 2 dead-time and frame-grid adjustment (`0.36/f_c` default), steps 3 to 5 calibrated `CV²` tests and cross-patch combination, step 6 composite-null GLRT comparator (2-exponential mixture vs. 2-step hypoexponential with `2,000`-draw parametric bootstrap and secondary single-exponential LRT), and step 7 control power simulation plus Section 5 failure checks.

`benchmark/whole_sample/run_f1_atpase_validation.py` runs the full pipeline on the cached rotary F₁-ATPase 120-degree step dwells ([Zenodo 5567245](https://doi.org/10.5281/zenodo.5567245), CC0 1.0; NOT CFTR) and writes `benchmark/whole_sample/f1_atpase_full_pipeline.json` (`--check` verifies reproducibility): at `3 mM` ATP (`1,599` dwells), both `CV²` (`0.4166`, `p = 5e-5`) and the GLRT comparator (`lambda_comp = 627.1985`, `p = 0.0005`) reject a 2-exponential mixture; at `1 mM` ATPγS (`192` dwells), `CV²` does not reject (`0.8131`, `p = 0.0767`) while the GLRT comparator rejects (`lambda_comp = 13.9974`, `p = 0.001`) and simulated `CV²` power at the fitted rates is `0.6235` (`< 0.80`, so Section 5 failure is not triggered); and at binding-limited `300 nM` ATP (`443` dwells, treated as reference control), neither rejects (`CV² = 1.4058`, `lambda_comp = 0.0`, `p = 1.0`) with `1.0` (`100%` rounded) simulated control power at scale-matched Variant A rate ratio `1.5` and `0.933` at `1 mM` ATPγS rate ratio `4.52`. No CFTR recording has been analyzed; every CFTR result is a simulation.

## Run it

Python 3 with the two packages in `requirements.txt`.

```bash
pip install -r requirements.txt
python benchmark/single_channel_sample_size.py
python benchmark/macroscopic_patch_clamp_benchmark.py
python benchmark/whole_sample/cv2_burst_test.py
python benchmark/whole_sample/run_on_patches.py --self-test
python benchmark/whole_sample/run_f1_atpase_validation.py --check
python decay_check.py --self-test
python benchmark/head_to_head.py
python -B -m unittest discover -s benchmark -p "test_*.py" -v
```

Except `run_on_patches.py`, `decay_check.py`, `head_to_head.py`, `benchmark/worst_case/` and the tests, the scripts are copied byte for byte from the sealed package, because the briefing quotes the checksums of two of them and of the draft protocol. Two scripts therefore still name files that are not part of this release: a docstring in `benchmark/validate_fluorescence_benchmark.py` and comments in `benchmark/controls/gap1_sigma_lambda.py`.

## What is not included

- The Lean sources for the supporting lemmas, and a cross-domain synthetic test suite. Both share files with a separate study that is not released. The briefing names the lemmas it relies on; a reader cannot re-run that formal check from this folder, and no number in the briefing depends on it.
- An earlier findings log and an engine specification, which the briefing supersedes.
- The raw public datasets. `benchmark/out/` holds small derived caches (histograms and correlation tables); the originals are at the links below. The Dataset 1 results (Zenodo 14848839) have no cache here: re-running them needs the raw download, with its folder given in the environment variable `ZENODO_14848839_RAW`.
- On 2026-12-24 the status, comparison and physics notes above were added, and `run_on_patches.py` was corrected: with `--no-compare` it had reported agreement with a likelihood analysis that had not run.
- The text differs from the sealed version 6 in a few places: the byline, the references to the files listed above, and wording lowered in a last review on 2026-11-14. No number was changed.

## Public data used

Licences were read from each Zenodo record on 2026-11-14. The derived caches in `benchmark/out/` keep the licence of their source.

| Zenodo record | Depositors (first listed) | Licence | Cache here |
| :--- | :--- | :--- | :--- |
| [14848839](https://doi.org/10.5281/zenodo.14848839) | Gäbler, Jain, Then and others | CC BY-SA 4.0 | none |
| [1249497](https://doi.org/10.5281/zenodo.1249497) | Hugel and others | CC BY 4.0 | `hellenkamp2018_zen1249497_histograms.npz` |
| [7656540](https://doi.org/10.5281/zenodo.7656540) | Wetzker | CC BY 4.0 | `zenodo7656540_leica_stellaris8_tissue_flim.npz` |
| [17207776](https://doi.org/10.5281/zenodo.17207776) | Chaney | CC0 1.0 | `zenodo17207776_nsls2_xpcs.npz` |
| [15476468](https://doi.org/10.5281/zenodo.15476468) | Trybek | CC BY 4.0 | `zenodo15476468_bk_channel.npz` |
| [5567245](https://doi.org/10.5281/zenodo.5567245) | Kobayashi, Ueno, Li and others | CC0 1.0 | `zenodo5567245_f1_atpase.npz` |
| [5533877](https://doi.org/10.5281/zenodo.5533877) | Larobina, Pommella, Philippe and others | CC BY 4.0 | `zenodo5533877_mucus_gel.npz` |
| [4574851](https://doi.org/10.5281/zenodo.4574851) | Anderson and others | CC BY 4.0 | `zenodo4574851_grb180805a.npz` |
| [15278967](https://doi.org/10.5281/zenodo.15278967), [15229515](https://doi.org/10.5281/zenodo.15229515) | Li and others; Hinds, Perley, Sollerman and others | CC BY 4.0 | `zenodo15229515_15278967_cosmic_triad.npz` |
| [7215281](https://doi.org/10.5281/zenodo.7215281) | Savchenko and others | CC BY 4.0 | none |

None of these datasets contains CFTR recordings or patient data. Using them implies no endorsement by their depositors.

## Licence

Code in this folder is MIT ([`../LICENSE`](../LICENSE)). The text of the briefing and the three spec documents is CC0-1.0. The briefing and the methods note state it; it applies to the other two spec documents as well. The derived caches keep the licence of the dataset they come from.

`SHA256SUMS.txt` lists a checksum for every file in this folder.
