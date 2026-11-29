# benchmarks/review_loop_trial

A planted-defect trial of the lab's benchmark review loop: 35 seeded protocol defects (five in each of seven classes) and 18 clean controls, each reviewed once, blind, by three local model families and a Claude seat. See `done.md` for the pre-registration, the amendments, the results and the limits.

**Not medical advice.** This measures how well model reviewers catch planted errors in changes to the lab's own benchmark folders. It is a process check, not a scientific result about CF, and no person outside the agent loop has read it.

## What is here

- `done.md`: pre-registration (written before any run), two amendments (a lenient secondary metric and a prompt-priming limit), run record and results.
- `packets/P001.md` to `P053.md`: the review packets as given to every reviewer.
- `key/manifest.json`: the answer key. It was hidden during the run; the set is now spent.
- `results/<seat>/P###.json`: every raw reviewer reply; `results_summary.json`: the scorer's output.
- `reviewer_schema.json`, `run_seat.py`, `score.py`, `stats.py`, `analysis.py`, `test_review_loop_trial.py`.

## Run

```powershell
python -m unittest discover -s benchmarks/review_loop_trial -v
python benchmarks/review_loop_trial/score.py --packets benchmarks/review_loop_trial/packets --manifest benchmarks/review_loop_trial/key/manifest.json --results benchmarks/review_loop_trial/results
python benchmarks/review_loop_trial/analysis.py
```

Re-running the local seats (`run_seat.py --model <name>`) needs Ollama and the models named in `done.md`.
