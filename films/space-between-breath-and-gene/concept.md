# Concept: "The Space Between the Breath and the Gene" (2026-12-22)

**Task:** `T-0973` (4K `3840x2160` Cycles baseline, grounded in `T-0975` and `T-0976`)
**Logline:** From an ordinary breath down to a single salt doorway and back through the airway mucus barrier, showing why crossing that space is one of the hardest physical problems in medicine — and stripping away our own paint at the end so viewers can see what is measured and what we invented.

**Guide:** One soft point of warm amber light (`#E8A855`), held at constant screen size, casting no shadow and never touching real-data geometry. No face, no vehicle, no catchphrase, and nothing from any existing show or franchise.

**Color and shape rule:** Shapes come from measured cryo-EM data (`rcsb-pdb-5uak`, `rcsb-pdb-8eiq`, `rcsb-pdb-9dw9` Chain A only) or cited airway geometry; colors are imagined for legibility with strictly one job per color (`color_jobs.json`). Zero digits, letters, variant names, or UI elements appear inside any 3D render.

## Color jobs (5 colors — strictly one job each, zero illness tones)

| Color | Hex | Exclusive job |
| --- | --- | --- |
| Cool Alabaster | `#E6E9EE` | Real cryo-EM geometry (`CFTR`: `5UAK`, `8EIQ`, `9DW9` Chain A isolated) |
| Deep Slate Navy | `#101926` | Open spatial void (oblique framing; never dead-on circular eye readings) |
| Translucent Ice-Quartz | `#AFC6D9` | Drawn airway anatomy (bilayer, `MUC5B`/`MUC5AC` mesh, flattened cilia, apical tight junctions, basal cell) |
| Warm Amber | `#E8A855` | Guide light only (constant screen size, casts no shadow) |
| Burnished Copper | `#C67B5C` | `invented` scale-comparison beads (*not* a medicine; trajectories driven by `T-0975` SHA-256 sweep) |

## The trip (about 150 s, 4K `3840x2160` @ 24 fps)

| # | s | We see | Real? |
| --- | --- | --- | --- |
| 1 | 0–22 | Slow oblique dolly along an ice-quartz membrane (tilted off-axis); measured alabaster `CFTR` (`5UAK` ATP-free, hard-cut to `8EIQ` elexacaftor/tezacaftor/ivacaftor + ATP-bound with `E1371Q` disclosed, hard-cut to `9DW9` **Chain A only** excluding bovine PKA-C). | **real** (`rcsb-pdb-5uak`, `rcsb-pdb-8eiq`, `rcsb-pdb-9dw9` Chain A) |
| 2 | 22–42 | Hard cut (zero morphing) to an unbroken stretch of ice-quartz membrane where an instruction ended early and no full doorway was built. | drawn (`invented` unbuilt-channel gap) |
| 3 | 42–75 | Declared scale hand-off (~4 nm -> ~140 nm -> ~25 um) pulling back into dense translucent `MUC5B`/`MUC5AC` hydrogel resting above **flattened** airway cilia (no healed ciliary rebound). | drawn (`invented` fibers & cilia scaled to cited bounds) |
| 4 | 75–105 | **The Honest Stall (goosebumps hinge):** Burnished copper scale-comparison beads driven by the locked `T-0975` SHA-256 transport sweeps (`benchmarks/mucus_pareto/pareto_frontier.json`, `sha256: fe63ee33...`, `924` points; paired with sibling `mucus_diffusion_pareto.json`, `sha256: 625b5aaa...`, `2,268` points): a tiny bead slips through the mesh pores; a larger bead brushes the tangled strands and gently **halts** short of apical tight junctions guarding the tucked basal cell. Score drops to pure silence on the exact stall frame. | drawn shapes; motion **sourced** (`pareto_frontier.json` & `mucus_diffusion_pareto.json` + SHA-256) |
| 5 | 105–135 | **The Coda Drain:** Return orbit around real alabaster cryo-EM `CFTR` as every invented color, glow, guide point, and drawn strand peels away until only bare neutral measured geometry remains. | **real** (`rcsb-pdb-8eiq` / `rcsb-pdb-9dw9` Chain A) + drawn layers removed |
| 6 | 135–150 | Clean 2D end cards (`render_cards.py`, local HTML) naming measured structures, invented layers, non-affiliation, and the belief / non-promise line. | 2D card (`render_cards.py`) |

## Narration (12 lines, checked by `studio_check.py narration`)

See `narration.json` beside this brief. Opening sentence (locked by `Gemini Carbon (High)` council seat):
> *"Room for an ordinary breath begins at a tiny salt doorway in the lung, and sometimes the instruction stops before that doorway is built."*

## Needs a yes (before any look-dev or GPU queue)

1. Maintainer sign-off on this Stage 0 concept, 6-shot arc, and `narration.json` (`12` lines).
2. Confirmation that `T-0975` (`benchmarks/mucus_pareto/pareto_frontier.json`, `films/space-between-breath-and-gene/mucus_diffusion_pareto.json`, and `rcsb-pdb-9dw9` Chain A) is merged and locked as the computational source of truth.
3. Approval of the **4K (`3840x2160`)** Cycles render budget envelope (**~11.5 GPU-hours** across ~2,880 rendered frames at 384 samples on one RTX 5090 via `gpu_run.py --no-ollama`), strictly gated behind:
   - Stage 2 locked audio-first radio cut (`VoxCPM2` + Whisper word gate + `ACE-Step 1.5`),
   - 3-frame per-shot benchmark (`render_budget.py --safety 1.2`), and
   - silent `960x540` @ 32-sample motion preview cut to locked audio *before* overnight 4K queueing.

## Risks & mandatory guardrails

- **Truth (PDB caveats):** Never call `5UAK`, `8EIQ`, or `9DW9` *"misfolded"* or *"open doorway"*. Isolate **Chain A** on `9DW9` (drops bovine PKA-C) and disclose `E1371Q` on `8EIQ` & `9DW9`. Never state pre-March-2026 registry ineligibility percentages in present tense.
- **Truth (delivery physics):** Copper beads are explicitly `invented(scale-comparison beads, not a medicine)`. Real airway trapping involves charge/mucoadhesion and tolerability, not size alone; cilia remain flattened (never healed rebound), and apical tight junctions sit above basal stem cells.
- **Taste & banned shapes:** Zero faces or circular eye-like openings (keep oblique framing); zero yellow-green or red illness tones; zero digits/letters in 3D; zero cure promises.
- **Engine baseline:** Blender 5.x Cycles is the guaranteed baseline. Optional headless Unreal Engine 5.8 bake-off (`T-0974`) is decoupled and never blocks `T-0973`.
- **Grounding tags:** Use strictly `sourced(...)` and `invented(...)` in `grounding.json` until `studio_check.py` and `grounding_guard.py` are co-updated for any additional tag kind.
