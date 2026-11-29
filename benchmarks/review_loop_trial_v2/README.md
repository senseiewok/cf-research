# benchmarks/review_loop_trial_v2

Five fresh, unplanted base packets (`B01` to `B05`) for a second, small trial of the lab's benchmark review loop, in which the maintainer plants the defects by hand. Nothing here has been run, and no model has reviewed any of these packets.

**Not medical advice.** This measures how well model reviewers catch errors in changes to the lab's own benchmark folders. It is a process check, not a scientific result about CF, and no person outside the lab has read any of it.

## What this is

The first planted-defect trial (`benchmarks/review_loop_trial/`) is spent: its packets, answer key and results are public in that folder, so any reviewer that has read them is no longer blind, and one model family planted every defect. This folder is the start of a replacement for the planting step.

Each packet has the same shape as the first trial's packets: a title naming the benchmark folder, a short author description, the benchmark's real committed `done.md` (cut at 6,000 characters with a `[truncated]` marker where needed), and one diff hunk. Every base diff is a **benign** change (a comment, an equivalent rewrite, a message). Each was checked to apply to the real file text (`git apply --check` on the diff section, from a clean checkout at cf-research commit `1773c7e`), the patched files compile, and the existing unit tests or audit of each touched benchmark folder pass with the base diff applied. The base diffs change no result.

| Packet | Benchmark folder | File touched |
|-|-|-|
| `B01` | `results_posting_by_sponsor` | `results_posting_by_sponsor.py` |
| `B02` | `cryoem_packing_compliance` | `cryoem_packing_compliance_benchmark.py` |
| `B03` | `infection_outcomes` | `independent_audit.py` |
| `B04` | `cryoem_potentiation` | `cryoem_potentiation_benchmark.py` |
| `B05` | `cryoem_gating_kinematics` | `cryoem_gating_kinematics_benchmark.py` |

The five folders were picked because the first trial used none of them, or only one of them once, as a clean control (`cryoem_packing_compliance` and `results_posting_by_sponsor` were never used as controls).

`HOWTO.md` says how the maintainer plants, keys, shuffles, runs and scores them.

## Limits, in plain words

- **Five packets cannot give a rate.** One packet moves a catch rate by 20 percentage points, and even five of five caught has a 95% lower bound near 48%. They cannot give per-class rates. They are a sanity check on whether the planter's family mattered: whether defects a person plants are caught about as often as the model-planted ones in the first trial.
- **The planter is one person and the defects are hand-made.** They may be easier or harder than real mistakes. A caught defect on a made-up diff is not a measure of real protocol review.
- **The answer key must stay hidden until scoring.** If a reviewer, or an agent with repository access, can read the key or compare a planted packet with its base here, the set is spent. Hold this folder out of any merged branch until scoring is finished, or treat only reviewers with no repository access as blind.
- **The reviewer prompt in `run_seat.py` names the seven defect classes**, as in the first trial, so catch rates are an upper bound on unprompted review.
- **Packets rest on one commit.** The diffs apply to the benchmark files as of cf-research commit `1773c7e`. If those files change, re-check with `git apply --check`.
- **Unplanted bases are valid clean controls.** Any base the maintainer does not plant can be scored as a control (a false alarm there is a reviewer raising a defect on a benign change).
