# `benchmarks/mucus_pareto/` — Coupled Delivery-Barrier Pareto Frontier (`T-0975`)

Pre-registered deterministic biophysical sweep composing `tools/discovery/mrna_lnp_nebulizer_shear_stability.py` and `tools/discovery/mucus_barrier_screener.py` via `tools/discovery/delivery_barrier_pareto.py`, audited by an independent zero-shared-import second method (`independent_pareto_audit.py`).

## Single Source of Truth
- `done.md` — pre-registered success test, positive controls, and fixed 924-point grid (committed in an earlier commit than `claim_ledger.json`).
- `pareto_frontier.json` — deterministic SHA-256 self-checksummed payload (`payload_sha256: fe63ee331015489116f001ce4269ee8082f1f38a2148a6b3baeecd5938a98c08`) for `T-0973` (4K film Act II), `T-0976` (Lean 4 invariants), and `T-0977` (`.ai` web explorer).
- `claim_ledger.json` + `failures.jsonl` — `discovery-practice` record checked by `check_claim_ledger.py --git`.

## Run Verification
```bash
python tools/discovery/delivery_barrier_pareto.py --check
python benchmarks/mucus_pareto/independent_pareto_audit.py --check --verify-defects
python -m unittest discover -s benchmarks/mucus_pareto -p 'test_*.py' -v
python ../cf-lab/.claude/skills/discovery-practice/scripts/check_claim_ledger.py --git benchmarks/mucus_pareto/claim_ledger.json
```
