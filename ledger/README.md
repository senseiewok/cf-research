# ledger/

Logs of real errors from working sessions and the stated prediction ledger of Sensei Ewok's CF Lab.

## What's inside

| File | What it is | Status |
| :--- | :--- | :--- |
| [`predictions.jsonl`](predictions.jsonl) | One JSON line per stated prediction: id, date, one-sentence prediction, refutation observation, prior art DOIs, standard baseline method, measured public data source (or 'none'), outcome (`supported`, `refuted`, `could_not_test`, `open`), and outside reader check. | Seeded with PRED-0001 (2026-11-14) |
| [`check_predictions.py`](check_predictions.py) | Deterministic validator for `predictions.jsonl` enforcing Discovery Protocol invariants (`docs/lab-focus-2026-11-14.md`). Standard library only. | Working, audited |
| [`test_predictions.py`](test_predictions.py) | Unit tests for schema validation, invariant enforcement, and CLI execution. | 93 tests, 100% pass |
| [`2026-10-04-first-session.md`](2026-10-04-first-session.md) | First error ledger from session logs. | Working, 2026-10-04 |
| [`2026-10-07-second-session.md`](2026-10-07-second-session.md) | Second error ledger from session logs. | Working, 2026-10-07 |
| [`tally.py`](tally.py) | Script to tally error ledger rows by first detector and error class. | Self-check passing |

---

## The Discovery Protocol (`predictions.jsonl`)

The maintainer established the lab's direction on 2026-11-14 (`docs/lab-focus-2026-11-14.md`):

> *A simulation proposes; only a measurement tests. From now on the research sentinel works on one stated prediction at a time.*

### Invariants enforced by `check_predictions.py`:

1. **One line per prediction (`JSONL`)**: Every line is a valid JSON dictionary with no trailing syntax errors.
2. **Required fields**:
   - `id`: Unique identifier formatted as `PRED-NNNN` (e.g. `PRED-0001`).
   - `date`: ISO calendar date string `YYYY-MM-DD`.
   - `prediction`: One sentence stating the prediction clearly.
   - `refutation_observation`: The specific empirical observation that would refute the prediction.
   - `prior_art_dois`: Array of valid DOI strings (`10.xxxx/...`) documenting prior work.
   - `standard_method`: Standard method the proposed idea must match or beat.
   - `measured_public_data`: Admitted source ID from `sources/catalog.yaml`, or `"none"` if no empirical data is publicly available.
   - `outcome`: Strictly one of `supported`, `refuted`, `could_not_test`, or `open`.
   - `checked_by_outside_reader`: Boolean (`true` or `false`).
3. **Single open prediction invariant**: At most ONE prediction may have `outcome == "open"` at any time. A new prediction may only be opened once the previous prediction has been closed by a test, refutation, or filed data request.
4. **Independent review invariant**: An outcome may not be labeled `supported` without `checked_by_outside_reader: true`. Nothing is called a result on a public page until someone outside the lab has checked it.

### Validator v2 (T-0962)

Every row except the legacy set must carry: `reader_kind` on `supported` entries (`model_same_family`, `model_cross_family`, `model_family_unstated`, `human_outside`); `checked_by_outside_reader: true` only with `reader_kind: human_outside` and a `reader_locator` that is an http(s) URL, a DOI or an issue reference (a bare name is rejected); `data_family` and `look_count` when an evaluation set is reused; and `interval_low`, `interval_high`, `interval_method` (finite numbers, low <= high) on any `supported` or `refuted` verdict whose prediction or refutation observation states a threshold (`>=`, `<=`, `<`, `>`, the unicode symbols, `at least N`, `at most N`, `exceeds N`; `->` and `=>` arrows do not count).

**Legacy is frozen by id and pinned by hash.** PRED-0001 through PRED-0018 are the legacy rows: their v2 rule violations are warnings, or errors under `python ledger/check_predictions.py --strict`. Separately, lines 1-18 of `predictions.jsonl` are pinned by the SHA-256 of each raw line (`LEGACY_LINE_SHA256` in `check_predictions.py`): lines 1-18 must exist, in order, byte for byte. Any edit, deletion or reorder of them is an error, always, with or without `--strict`. A non-string `id` is an error, not a crash. Any other id is a v2 row and must pass, whatever its `date` says, so backdating does not earn legacy treatment. Retro-fit is by appended amendment lines (`{"amendment_of": "PRED-00XX", ...}`) that may not carry original-row fields or change a verdict; a later amendment supersedes an earlier one (history lines are never edited).

**Reuse.** Rows share an evaluation set by `evaluation_set_id`, or (without one) by the same `N-variant` split and the same cited PRED ids, or by citing each other in the prediction or refutation observation. Every reuse group must share one `data_family`, with distinct, increasing `look_count` values in file order.

**Reader amendments.** `outside_reader_status: not_yet_human` supersedes the old boolean on legacy rows only; on a v2 row it is an error. These rules apply to rows, amendments and merged records alike (the checker re-validates the merged effective record after every amendment): `reader_kind: human_outside` holds if and only if `outside_reader_status` is `human_outside_confirmed`, and whenever the effective `reader_kind` is `human_outside` the `reader_locator` must be an `http(s)://` URL, a DOI (`10.xxxx/...`), or an issue or pull request reference `owner/repo#123`, otherwise it is rejected. A locator is also rejected when it contains, as a whole word in any case and anywhere in the string, any of: gemini, claude, gpt, qwen, gemma, llama, opus, sonnet, fable, mistral, nemotron, ornith, hydrogen, carbon, neon, argon, deepseek, grok, bonsai, flint, codex, copilot, o3, phi, command-r. A URL whose slug contains such a word as a whole word is rejected too; that is an accepted trade-off. It is also rejected when it points into the lab's own organisation (owner `senseiewok`, a `github.com/senseiewok/...` URL, or the lab's own sites), because a model's own pull request there would qualify. Once a confirmation exists, a later amendment may change `reader_locator`, `reader_kind` or `outside_reader_status` only if it is itself a fully valid confirmation. `model_family_unstated` records a model reader whose authoring family the notes do not give; `model_cross_family` is for notes that state both families.

**What the checker cannot do.** It validates form only. No code can prove that a locator names a person, that the person is human, or that they are outside the lab. A human-reader claim must be added through a pull request that the maintainer approves; the checker only refuses the forms a model reviewer would most easily slip through.

**Approved by the maintainer in chat on 2026-11-28 (a Fable decision seat and a review round recommended it):** v2 changes what the reader field means. Before, a blind model reviewer satisfied `checked_by_outside_reader`; now only an identified human outside the lab (by URL, DOI or issue reference) does. **The maintainer is not an outside reader**: an outside reader is a person outside the lab, identified by an external URL, DOI or issue reference (a bare name is not accepted), and only the maintainer adds such an entry, through a pull request the maintainer merges, using a locator the maintainer provides. An agent never originates a locator. Prefer a URL or DOI over a private person's name unless they consent. Until an outside reader exists, no row is a result, and every row with `checked_by_outside_reader: true` carries an amendment marking it `not_yet_human`.

---

## How to check and test

```bash
# Validate the prediction ledger
python ledger/check_predictions.py

# Run prediction unit tests
python -m unittest discover -s ledger -v

# Run error ledger tally self-check
python ledger/tally.py --self-check
```
