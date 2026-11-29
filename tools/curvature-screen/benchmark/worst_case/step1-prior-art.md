# Step 1: prior art, the published CFTR burst-duration likelihood analysis (T-0964)

Tier: T0 (read by an agent through the Scite full-text tool; not read by an outside person). Date: 2026-11-28.

## Paper and DOI check

- DOI `10.1073/pnas.0911061107`, checked with `verify_papers`: status "verified", no editorial notice, no contrasting evidence, not in a predatory journal.
- Title returned by the tool: "Strict coupling between CFTR's catalytic cycle and gating of its Cl- ion pore revealed by distributions of open channel burst durations". The tool lists the year as 2009 (the package cites 2010; the print year is not shown in the tool output, so I do not assert it).
- The tool output did not return author names. The package's attribution (Csanady, Vergani, Gadsby) is from memory and is **not confirmed by what I read**.
- Full text was returned by `read_fulltext` (main text, Results, Discussion, Methods start, figure legends). The supplementary text ("SI Text", Figs. S1 to S3) was **not** available to me, so the fitting details (optimizer, how the dead time was handled inside the likelihood) are not read.
- Note: the `search_literature` tool ignored my query (it returned unrelated records), so this paper was found by DOI, not by a search hit.

## What was measured

Open-burst durations from single active CFTR channels in excised inside-out patches (Xenopus oocytes), wild type and mutants, with ATP. Counts stated in the Results: wild type after PKA removal 1,441 bursts in 2 mM ATP; fully phosphorylated wild type 1,085 bursts; D1370N 530 bursts; K464A 2,327 bursts. Only events longer than t_low = 6 ms were analysed; the stated filter dead time was 1.8 ms (Results, "Peaked Burst Duration Distributions...").

## Which statistic

Maximum-likelihood fits of the burst-duration histogram, compared by the log-likelihood ratio (delta LL, with a P value). Scheme 1 is the reversible closed-open model (a single exponential). Scheme 2 is the cyclic model with two sequential open steps, fitted here with the reverse rate k-1 fixed to zero (two free parameters). There is no CV^2 or other moment statistic in the paper.

## What it found

- Wild type, partially phosphorylated: the two-step fit beat the single exponential, delta LL = 18.01, P = 2e-9 (Results, "Peaked Burst Duration Distributions").
- Wild type, fully phosphorylated: delta LL = 17.34, P = 4e-9 (Results, "Phosphorylation Slows Both Sequential Steps").
- D1370N (non-hydrolytic control): no improvement, delta LL = 0 (Results, "Burst Duration Distribution of Nonhydrolytic Mutant D1370N"). Two positive exponentials improved the D1370N fit slightly (delta LL = 3.24, P = 0.03), which the authors read as a mixture of two kinds of burst.
- The fitted step-rate ratio for wild type is about 11 (k2/k1), with about 92% of burst time spent in the first (slow) step.
- The authors state that the distribution shows "a clear peak, rather than monotonic decay" for wild type (Results; this is the one quote used here, under 15 words).
- Rates the paper reports that matter for the parameter box: intraburst closures about 10 ms, interburst closures about 1 s (Results, opening paragraph).

## Does it already answer the CFTR question by likelihood?

Yes, as reported by the authors and as I read it from the full text; not independently verified. For the question "is the wild-type CFTR open-burst distribution a single exponential (reversible two-state)", the paper reports that the single exponential is rejected by likelihood on more than 1,000 bursts per condition, and a hydrolysis-deficient control does not reject. Do not cite a year or authors for this paper until they are read from the PNAS page.

Two caveats, stated from what I read:

1. The comparison is single exponential against sequential two-step. A peaked (interior-mode) density cannot be a positive mixture of exponentials, so the result also excludes a mixture in practice, but the paper does not run the composite test "mixture of up to two exponentials against two steps" that the package's step-6 comparator runs. I did not find that test in the text.
2. The data are single-channel patches from the authors' own laboratory under their burst criterion and a 6 ms lower cut; nothing here tests how a different dead time, filter, burst criterion or channel count would shift the result (that is what step 2 simulates).

## Size of the claim for this package

**The CV^2 screen agrees with likelihood** on this question at best; it cannot add a CFTR finding. It does not reach the paper's power: the package's own simulation gives 29.5% for the three-bin test and about 100% for likelihood at N=300. The only open value of the screen is as a cheap check on new data or a different instrument, and the open question that this package can still ask is whether the instrument pipeline can fake a rejection (the worst-case search in `done.md`). No CFTR recording has been analysed by this package.
