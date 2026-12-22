# Stage 1 Council Decision & Merged Changes — `T-0973`, `T-0977`, `T-0978` (2026-12-22)

## Quorum & Votes (`3–0 APPROVE_WITH_MUSTS`)

| Seat | Role | Model Family | Vote |
| --- | --- | --- | --- |
| Seat 1 | Science, Grounding & Honesty | `Gemini Carbon (High)` | `APPROVE_WITH_MUSTS` |
| Seat 2 | Director, Audio & UX Craft | `Gemini Neon (High)` | `APPROVE_WITH_MUSTS` |
| Seat 3 | Local Cross-Family Challenger | `qwen3.8:27b-64k` (Ollama) | `APPROVE_WITH_MUSTS` |

## Merged MUST Changes (Resolved in this commit before Stage 2 Voicing)

1. **`L07` epistemic status & bead parity (Seat 1 MUST #1):** Reclassified `L07` from `"sourced"` (removed Lai 2007 cervicovaginal reference) to `"describes-film"`, stating explicitly that both copper comparison beads are neutral-coated and differ only in diameter in our deterministic simulation.
2. **Primary Pareto SSOT & raw file SHA-256 (Seat 1 MUST #2):** Locked `films/space-between-breath-and-gene/mucus_diffusion_pareto.json` (raw file `sha256: 625b5aaa3f098db9c67c93b299da7eb1e361afe9a328b15156fd737e6f4ff7cf`, `2,268` evaluations) as the primary Shot 4 film & `T-0977` SSOT, keeping `benchmarks/mucus_pareto/pareto_frontier.json` (`924` evaluations) as the explicit companion Renkin-shear ledger.
3. **Full legend pointers & `L10` Coda coverage (Seat 1 MUST #3, Seat 2 MUST #1):** Added early legend cues in `L02` (warm amber guide, ice-quartz membrane, separate frozen cryo-EM snapshots) and expanded `L10` to name every invented layer (colors, warm amber guide light, drawn membrane, mucus strands, flattened cilia, cell seals, basal cell, and copper comparison beads).
4. **Shot/pause alignment & Honest Stall air (Seat 2 MUST #2):** Added `shot` and `pause_after_s` to all 12 lines in `narration.json`, moved `L04` (`44.0 s`) into Shot 3 and `L06` (`76.5 s`) into Shot 4, and reserved `3.0 s` pure silence after `L07`.
5. **Optical separation & pre-declared allowances (Seat 2 MUST #3, Seat 3 MUST #1–#3):** Added `>= 20 L*` CVD luminance contrast and zero-bloom rules to `color_jobs.json`; committed `"declared": "before"` allowances in `film-spec.json`; locked the programmatic pre-4K gates (audio-lock hard stop, `9DW9` Chain A atom assertion in `grounding_guard.py`, and 256-sample 3-frame noise check before 384-sample scaling).

## Locked Stage 2 Audio Direction (Seat 2)

- **Voice (`VoxCPM2`):** Warm, unhurried essayist timbre; audition 4–5 `design` seeds on `L01`+`L07`, lock one `reference` WAV, voice all 12 lines x 3 seeds, gate with local `Whisper large-v3-turbo` (`word_gate.py --max-wer 0.10`, `0` lost/added negations), master at `-19 LUFS` / `-2 dBTP` (no per-line limiter).
- **Score (`ACE-Step 1.5` Turbo, `[Instrumental]`, `"no vocals"`):** Single modal key **D Dorian** at **98–104 BPM** (felt piano ostinato + pizzicato/cello pulse -> marimba/muted-string scale zoom -> solo felt piano peeling to an unresolved open fifth/suspended 2nd under `L11` `"cure"`).
- **Honest Stall Silence Cue:** 180 ms exponential drop to `-62 dBFS` room tone right after `L07` (`"and stops."`), holding `3.0 s` before `L08` enters *a cappella*.

## Non-Negotiable Guardrails for `T-0977` (`senseiewok/.ai`) & `T-0978` (`informatico.ai`)

- **Two-Column Lean 4 vs. Biophysics Split (`AH-13`):** Keep Column A (`Invariants.lean` pure `Nat` proofs: compartmental conservation, `renkinNum` cutoff/monotonicity, 2-objective co-monotonic Pareto exclusion) strictly separate from Column B (`model_value` numerical transport sweeps), with explicit `does_not_cover` disclosures (Amsden exponential vs. Renkin, sputum heterogeneity, DNA/actin bundles, tight-junction/endosomal crossing, clinical efficacy).
- **Registry & Clinical Dignity:** Keep `NCT05668741` (`COMPLETED`) and `NCT06515002` (`TERMINATED — Sponsor decision`) as non-coordinate text notes (`diameter`/`zeta` `not stated`), include the verbatim NLM disclaimer, no present-tense pre-March-2026 ineligibility shares, and EN/`es-MX` medical disclaimers.
- **Zero-Build Web Hygiene:** Zero `.innerHTML`, zero inline `.style.`, CSP-safe, zero pre-click YouTube requests (`film-facade.js`), reduced-motion support, and full EN/`es-MX` parity.
