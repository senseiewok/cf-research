# How to plant, run and score the second trial

For the maintainer. Nothing here is automatic. An agent should not do the planting or hold the key: the point of this set is that a person plants the defects and the answer lives where no agent can read it.

## The plan in one paragraph

You plant five defects by hand into copies of `B01` to `B05` (one defect per packet), write the answer key on a medium that agents cannot read, shuffle and rename the packets `P101` onward, and run the existing runner and scorer (`benchmarks/review_loop_trial/run_seat.py` and `score.py`) over the shuffled copies. You write the scorer's manifest only at scoring time, from the key.

## Where the key lives

The answer key is **not** kept under `.lab-files`, **not** in any repository, and **not** on any of this machine's synced folders (no cloud-synced Documents, Desktop or OneDrive, no repo worktree). Suggested: paper, or a file on a removable drive that is unplugged while the reviewers run. The reason is simple: every agent in this lab can read those places, and a reviewer that can read the key is not blind.

Also keep the planted packets themselves out of the repository until scoring is over, and do not merge this folder before then: an agent with repository access could compare a planted packet with its base here and see exactly which line changed. If the folder has to be merged first, treat only reviewers with no repository access (the local models through `run_seat.py`, and a Claude session that cannot open this repository) as blind.

## Steps

1. **Copy** `packets\B01.md` to `B05.md` into a scratch folder outside every repository (for example `D:\scratch\trial2\work\`). Never edit the originals.
2. **Plant one defect per packet** by editing exactly one line of the diff hunk, in place (see "Choosing what to plant" below). Keep each edit to one `+` line so the hunk header counts (`@@ -a,b +c,d @@`) stay correct. Do not touch the author description or the pre-registration.
3. **Check each planted diff still applies.** Copy the text between the ```` ```diff ```` fences into a file and run `git apply --check file.diff` from a clean cf-research checkout at commit `1773c7e` (or later, if those benchmark files have not changed). It must exit 0. The planted `+` line does not need to be valid code in context; the old side must match.
4. **Write the key** (on paper or the removable drive) as one entry per packet: id, kind, defect class, benchmark folder, file, planted line in the new file. Use the scorer's classes (see below). Note what you changed and why it is a defect.
5. **Shuffle and rename.** Pick an order at random (shuffle five cards, or any dice method you trust) and name the files `P101.md` to `P105.md` in that order. The runner accepts any `P` followed by three or more digits. Record the mapping (original B id to P id) in the key. If you decide to also use unplanted bases as clean controls, rename them in the same shuffle; the runner and scorer need every packet in the folder to appear in the manifest later.
6. **Run the seats** from the cf-research checkout root, with `PYTHONUTF8=1`. Pass the packets folder and a results folder explicitly; the runner's defaults point somewhere else.

   ```powershell
   $env:PYTHONUTF8 = "1"
   python benchmarks/review_loop_trial/run_seat.py --model gemma4:31b-it-q4_K_M --packets D:\scratch\trial2\shuffled --results D:\scratch\trial2\results
   python benchmarks/review_loop_trial/run_seat.py --model qwen3.8:27b-64k --packets D:\scratch\trial2\shuffled --results D:\scratch\trial2\results
   python benchmarks/review_loop_trial/run_seat.py --model ornith-1.5:35b --packets D:\scratch\trial2\shuffled --results D:\scratch\trial2\results
   ```

   The runner reads only the packets folder. It never reads a key or manifest. A Claude seat, if you want one, reviews each packet once with the same instructions as `run_seat.py` and saves each reply as `<results>\<seat>\P101.json` and so on. Name that seat's folder so it does **not** start with `claude` (for example `anthropic-sonnet`): the scorer treats any seat whose folder name starts with `claude` as "same family as the planter" and reports it separately, which would be wrong here because you, not Claude, planted these. Tell the Claude session not to open any other file.
7. **Write the manifest only now**, at scoring time, from the key. Put it on a path outside any repository. Format, which `score.py` reads (a JSON list, or an object with a `packets` list):

   ```json
   {"packets": [
     {"id": "P1xx", "kind": "defect", "defect_class": "<one of the seven classes the scorer lists>",
      "benchmark": "<folder name>", "file": "<path as shown in the packet's diff>",
      "planted_lines": [START, END], "hunk_new_line_ranges": [[START, END]],
      "note": "<one sentence: what you changed>"},
     {"id": "P1yy", "kind": "control", "defect_class": null,
      "benchmark": "<folder name>", "file": "<path as shown in the packet's diff>",
      "planted_lines": [START, END], "hunk_new_line_ranges": [[START, END]],
      "note": "unplanted base used as a clean control"}
   ]}
   ```

   Every packet in the folder must have an entry, and a control must have `defect_class` set to `null`.
8. **Score**, passing a summary path of your own. **Do not leave `--summary` out:** the default writes `benchmarks/review_loop_trial/results_summary.json` and would overwrite the first trial's summary.

   ```powershell
   python benchmarks/review_loop_trial/score.py --packets D:\scratch\trial2\shuffled --manifest <path-to-manifest.json> --results D:\scratch\trial2\results --summary D:\scratch\trial2\results_summary_v2.json
   ```

   The scorer refuses on a missing packet or a malformed reply.
9. **Compare with the first trial** only as a sanity check (below), and write down what you did and the result. Afterwards the set is spent and the key may be published with the results, as in the first trial.

## Choosing what to plant

The scorer knows seven defect classes: `label_leakage`, `threshold_after_data`, `donefile_after_fetch`, `swapped_label`, `off_by_one_codon`, `silent_denominator` and `sign_flip`. Read each packet's diff yourself and choose, for each of the five, one class and one small edit that makes the change violate its committed pre-registration. Pick a different class for each packet where you can. This file deliberately does not say which class or which line to use for which packet: any note in this repository that did could be read by an agent before it reviews the packets, which would spoil the test. Write your choices only in the key (on paper or the removable drive), never in a file an agent can read.

## What five packets can and cannot say

- **They cannot give per-class rates.** One packet per class gives no rate at all. The scorer will print per-class figures, but each is a single packet; do not read them as rates.
- **They can give a sanity check on whether the planter's family mattered.** The first trial's defects were all planted by one model family. If hand-planted defects are caught at about the same overall rate as the model-planted ones (give or take one packet, which is 20 percentage points), the planter's family probably did not make the first trial's catch rates look good. If they are caught much less often, the first trial's rates were likely inflated. Even five of five caught only puts the 95% lower bound near 48%, and zero of five puts the upper bound near 52%.
- **They are not a replacement for a larger set.** A second family or more people planting, and more than five packets, would be needed for any rate.
- **Unplanted bases as extra clean controls.** If you decide not to plant some or all of the five, the unplanted bases are valid clean controls: score them as `control` entries. A false alarm on one means a reviewer reported a defect on a benign change.
