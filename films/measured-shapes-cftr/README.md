# Measured Shapes: A CFTR Gallery

Companion archive for the lab's short science film [*Measured Shapes: A CFTR Gallery*](https://youtu.be/MBnIeIE3uhQ), showing 24 published cryo-EM structures of human CFTR (`UniProt P13569`) from the RCSB Protein Data Bank.

**Independent open-source research, not medical advice.** Every shape is a single frozen sample under one set of experimental conditions. Nothing in the film or these files shows how well a treatment works for anyone, or who is eligible for one.

## What is in this folder

This directory preserves the public, verifiable, non-binary record behind the film. Anyone can check every citation, sequence difference, color check, and caption without downloading video or coordinate binaries from git:

| Path | Contents |
|---|---|
| [`citation-sheet.json`](citation-sheet.json), [`citation-sheet.csv`](citation-sheet.csv) | 24 human CFTR cryo-EM entries (`5UAK`–`9Y4T`) with release dates, resolutions, render modes (`atomic model` vs `soft envelope` at `>= 6.0 Å`), residue-508 status, UniProt-numbered sequence differences, ligands, DOIs, and `CC0 1.0` provenance. |
| [`rcsb_query_q.json`](rcsb_query_q.json) | RCSB Search API query (`UniProt P13569`, `ELECTRON MICROSCOPY`) returning the 24 entries on 2026-11-28 (re-verified 2026-11-30 and 2026-12-01). Not a complete census. |
| [`provenance.json`](provenance.json) | SHA-256 digests and `files.rcsb.org` URLs for all 24 `.cif.gz` structure files (`CC0 1.0`, fetched individually at runtime rather than committed as binaries). |
| [`ledger.json`](ledger.json) | Claim-level provenance ledger (`count-rcsb`, `count-uniprot`, `f508del-set`, `8eiq-ligand-sites`, `r-region-modelled`, `authorship-groups`). |
| [`palette_cvd_v3.py`](palette_cvd_v3.py) | Verified v3 domain and molecule palette (linear RGB + sRGB hex) with Machado 2009 / CIEDE2000 color-vision simulation (`>= 9.8` across normal, protanopia, deuteranopia, tritanopia). |
| [`captions/`](captions/) | Reviewed English and Mexican Spanish (`es-MX`) `.srt` captions and described transcripts (`transcript_described_en.md`, `transcript_described_es-MX.md`). |
| [`scene_manifest.json`](scene_manifest.json), [`viewer/index.html`](viewer/index.html) | Lightweight manifest and local HTML shell hooking into [`../../tools/cftr-model/`](../../tools/cftr-model/README.md) so anyone revisiting the film can run an interactive 3D view locally once structures are fetched. |

## What is real vs. our arrangement

| Element | Origin | License / Basis |
|---|---|---|
| Atomic coordinates (`24` `.cif.gz` entries) | RCSB Protein Data Bank | `CC0 1.0` (wwPDB usage policy); credit to each paper's authors |
| Domain & topology boundaries (`P13569`) | UniProtKB | `CC BY 4.0` |
| Colors, lighting, pedestals, gallery layout, camera motion | Sensei Ewok CF Lab | `CC BY-SA 4.0` (film); `MIT` (code) |
| Narration voice & music | VoxCPM2 (`Apache-2.0`), ACE-Step 1.5 (`MIT`) | Open-weight local tools; computer voice, no real person |
| 3D rendering | Blender 5.2 & Molecular Nodes (`GPL-3.0-or-later`) | Open-source render pipeline |

## Reproduce locally

1. Fetch the `.cif.gz` files listed in `provenance.json` (respecting `files.rcsb.org` rate limits) and verify every SHA-256 hash against `provenance.json`.
2. Build per-structure traces into `tools/cftr-model/web/data/cftr/` with:
   ```sh
   python tools/cftr-model/build_traces.py --inputs <dir-with-cifs-and-p13569> --ids ALL --emit-lazy-dir tools/cftr-model/web/data/cftr
   ```
3. Run the palette check and unit tests:
   ```sh
   python films/measured-shapes-cftr/palette_cvd_v3.py
   cd tools/cftr-model/tests && python -m unittest test_data test_page_blocks test_cftr_cards test_film_artifacts -v
   ```
4. Launch the local viewer (`http://127.0.0.1:8080/`) via `python tools/cftr-model/serve.py`.
