# Concept: "The Space Between the Breath and the Gene" (2026-12-22)

**Task:** `T-0973` (4K `3840x2160` Cycles baseline, grounded in `T-0975` and `T-0976`)
**Stage 1 Council Status:** `APPROVED (3-0 APPROVE_WITH_MUSTS; all MUSTs integrated 2026-12-22 — see stage1_council_changes.md)`
**Logline:** From an ordinary breath down to a single salt doorway and back through the airway mucus barrier, showing why crossing that space is one of the hardest physical problems in medicine — and stripping away our own paint at the end so viewers can see what is measured and what we invented.

**Guide:** One soft point of warm amber light (`#E8A855`), held at constant screen size, casting no shadow and never touching real-data geometry. No face, no vehicle, no catchphrase, and nothing from any existing show or franchise.

**Color and shape rule:** Shapes come from measured cryo-EM data (`rcsb-pdb-5uak`, `rcsb-pdb-8eiq`, `rcsb-pdb-9dw9` Chain A only) or cited airway geometry; colors are imagined for legibility with strictly one job per color (`color_jobs.json`). Zero digits, letters, variant names, or UI elements appear inside any 3D render.

## Color jobs (5 colors — strictly one job each, zero illness tones)

| Color | Hex | Exclusive job |
| --- | --- | --- |
| Cool Alabaster | `#E6E9EE` | Real cryo-EM geometry (`CFTR`: `5UAK`, `8EIQ`, `9DW9` Chain A isolated; opaque raking key) |
| Deep Slate Navy | `#101926` | Open spatial void (oblique framing; never dead-on circular eye readings) |
| Translucent Ice-Quartz | `#AFC6D9` | Drawn airway anatomy (bilayer, `MUC5B`/`MUC5AC` mesh, flattened cilia, apical tight junctions, basal cell; lower-albedo Fresnel translucency, `ΔL* >= 20` vs. alabaster) |
| Warm Amber | `#E8A855` | Guide light only (constant screen size, casts no shadow, zero bloom bleed) |
| Burnished Copper | `#C67B5C` | `invented` scale-comparison beads (*not* a medicine; both passing & stalled beads share neutral coating and differ only by size driven by `mucus_diffusion_pareto.json`) |

## The trip (about 150 s, 4K `3840x2160` @ 24 fps)

| # | s | We see | Real? |
| --- | --- | --- | --- |
| 1 | 0–22 | Slow oblique dolly along a translucent ice-quartz membrane (tilted off-axis) with the warm amber guide; measured alabaster `CFTR` (`5UAK` ATP-free, hard-cut to `8EIQ` elexacaftor/tezacaftor/ivacaftor + ATP-bound with `E1371Q` disclosed, hard-cut to `9DW9` **Chain A only** excluding bovine PKA-C — separate frozen experimental snapshots, never one continuous movie). | **real** (`rcsb-pdb-5uak`, `rcsb-pdb-8eiq`, `rcsb-pdb-9dw9` Chain A) |
| 2 | 22–42 | Hard cut (zero morphing) to an unbroken stretch of ice-quartz membrane where an instruction ended early and no full doorway was built. | drawn (`invented` unbuilt-channel gap) |
| 3 | 42–75 | Declared scale hand-off (~4 nm -> ~140 nm -> ~25 um) pulling back into dense translucent `MUC5B`/`MUC5AC` hydrogel resting above **flattened** airway cilia (no healed ciliary rebound). | drawn (`invented` fibers & cilia scaled to cited bounds) |
| 4 | 75–105 | **The Honest Stall (goosebumps hinge):** Two neutral-coated burnished copper scale-comparison beads differing only in diameter, driven by our locked primary Shot 4 SSOT `films/space-between-breath-and-gene/mucus_diffusion_pareto.json` (raw file `sha256: 625b5aaa...`, `2,268` evaluations; accompanied by companion Renkin-shear ledger `benchmarks/mucus_pareto/pareto_frontier.json`, `924` evaluations): the smaller bead slips through the mesh pores; the larger bead catches on the strands and gently **halts** short of apical tight junctions guarding the tucked basal cell. On the exact stall frame after `L07`, the score drops in 180 ms to `-62 dBFS` room tone for 3.0 s of pure stillness before `L08` enters *a cappella*. | drawn shapes; motion **sourced** (`mucus_diffusion_pareto.json` + SHA-256) |
| 5 | 105–135 | **The Coda Drain:** Return orbit around real alabaster cryo-EM `CFTR` as every invented tint, warm amber guide, drawn membrane, mucus strand, flattened cilia, cell seal, basal cell, and copper bead peels away until only bare neutral measured geometry remains. | **real** (`rcsb-pdb-8eiq` / `rcsb-pdb-9dw9` Chain A) + drawn layers removed |
| 6 | 135–150 | Clean 2D end cards (`render_cards.py`, local HTML) naming measured structures, invented layers, non-affiliation, and the belief / non-promise line. | 2D card (`render_cards.py`) |

## Narration (12 lines, checked by `studio_check.py narration`)

See `narration.json` beside this brief. Every line carries explicit `shot` and `pause_after_s` timings, early legend pointers, `"describes-film"` status for simulated trajectories (`L07`), and full element coverage in `L10`. Opening sentence (locked by `Gemini Carbon (High)` council seat):
> *"Room for an ordinary breath begins at a tiny salt doorway in the lung, and sometimes the instruction stops before that doorway is built."*

## Stage 1 Council Approvals & Pre-4K Gates

1. **Stage 0 & Stage 1 Council (`3-0 APPROVE_WITH_MUSTS`):** Approved by `Gemini Carbon (High)`, `Gemini Neon (High)`, and local `qwen3.8:27b-64k` (`stage1_council_changes.md`) with all MUST changes incorporated before Stage 2 voicing.
2. **Frozen Computational SSOT:** `films/space-between-breath-and-gene/mucus_diffusion_pareto.json` (`sha256: 625b5aaa...`, Amsden obstruction + rigid-throat cutoff + electrostatic + shear + payload capacity) is locked as the single primary Shot 4 film & `T-0977` JSON SSOT, paired with `benchmarks/mucus_pareto/pareto_frontier.json` (Renkin + nebulizer-shear companion) and `T-0976` Lean 4 invariants (`senseiewok/math#28`).
3. **4K (`3840x2160`) Cycles Budget Envelope (~11.5 GPU-h on RTX 5090 via `gpu_run.py --no-ollama`):** Programmatically hard-gated behind:
   - Stage 2 locked audio-first radio cut (`VoxCPM2` + Whisper `word_gate.py --max-wer 0.10` + `ACE-Step 1.5` D Dorian pulse + `audio_gates.py`),
   - Mandatory `grounding_guard.py` assertion that `9DW9` isolates **Chain A only** (aborts if bovine PKA-C atoms appear),
   - 3-frame per-shot benchmark (`render_budget.py --safety 1.2`) starting at 256 samples (scaling to 384 only if noise variance <10%), and
   - Silent `960x540` @ 32-sample motion preview cut to locked audio *before* overnight 4K queueing.

## Risks & mandatory guardrails

- **Truth (PDB caveats):** Never call `5UAK`, `8EIQ`, or `9DW9` *"misfolded"* or *"open doorway"*. Isolate **Chain A** on `9DW9` (drops bovine PKA-C), disclose `E1371Q` on `8EIQ` & `9DW9`, and attribute `9DW9` pore state to Fiedorczuk et al. (`10.1073/pnas.2409049121`) beside the `eLife` bottleneck debate. Never state pre-March-2026 registry ineligibility percentages in present tense.
- **Truth (delivery physics):** Copper beads are explicitly `invented(scale-comparison beads, not a medicine)`. Real airway trapping involves charge/mucoadhesion and tolerability, not size alone; cilia remain flattened (never healed rebound), and apical tight junctions sit above basal stem cells.
- **Taste & banned shapes:** Zero faces or circular eye-like openings (keep oblique framing); zero yellow-green or red illness tones; zero digits/letters in 3D; zero cure promises.
- **Engine baseline:** Blender 5.x Cycles is the guaranteed baseline. Optional headless Unreal Engine 5.8 bake-off (`T-0974`) is decoupled and never blocks `T-0973`.
- **Grounding tags:** Use strictly `sourced(...)` and `invented(...)` in `grounding.json` until `studio_check.py` and `grounding_guard.py` are co-updated for any additional tag kind.
