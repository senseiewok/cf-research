#!/usr/bin/env python3
"""Verify that every folio Scite tally DOI is backed by a PASS row in sources/cite-check-ledger.jsonl.

Enforces AH-6 and AH-12 across folio files that print Scite Smart Citation polarity blocks:
any folio Python file containing a `scite` dict with polarity counts (`supporting`, `mentioning`,
`contrasting`, `citing_publications`) must reference a DOI that exists in
`sources/cite-check-ledger.jsonl` with `verdict == "PASS"`, `scite_verified == True`,
and a valid `scite_tally`.

Fails closed (exit 1) when a folio prints a Scite tally for a DOI absent from the ledger.
Supports `--planted-defect` as an inline positive control.

Zero network. Standard library only.
"""
from __future__ import annotations

import argparse
import ast
import json
import sys
import tempfile
from pathlib import Path

HERE = Path(__file__).resolve().parent
REPO_ROOT = HERE.parents[1]
DEFAULT_LEDGER = REPO_ROOT / "sources" / "cite-check-ledger.jsonl"
TALLY_KEYS = (
    "supporting",
    "mentioning",
    "contrasting",
    "contradicting",
    "citing_publications",
    "citingPublications",
)


def load_verified_scite_dois(ledger_path: Path | str | None = None) -> dict[str, dict]:
    """Return lowercase DOI -> ledger row for all PASS DOI rows with scite_verified and valid scite_tally."""
    lp = Path(ledger_path or DEFAULT_LEDGER)
    if not lp.exists():
        raise FileNotFoundError(f"Cite-check ledger not found: {lp}")
    verified: dict[str, dict] = {}
    for line in lp.read_text(encoding="utf-8").splitlines():
        line = line.strip()
        if not line:
            continue
        rec = json.loads(line)
        if str(rec.get("kind") or "").upper() != "DOI":
            continue
        if rec.get("verdict") != "PASS" or not bool(rec.get("scite_verified")):
            continue
        tally = rec.get("scite_tally")
        if not isinstance(tally, dict):
            continue
        doi = str(rec.get("id") or "").strip().lower()
        if doi:
            verified[doi] = rec
    return verified


def _iter_scite_dicts(obj: object) -> list[tuple[str, dict]]:
    """Recursively extract (fallback_doi, scite_dict) pairs from AST-evaluated folio literals."""
    found: list[tuple[str, dict]] = []
    if isinstance(obj, dict):
        parent_doi = str(obj.get("doi") or "").strip()
        sc = obj.get("scite")
        if isinstance(sc, dict) and any(isinstance(sc.get(k), int) for k in TALLY_KEYS):
            found.append((parent_doi, sc))
        for val in obj.values():
            if isinstance(val, (dict, list, tuple)):
                found.extend(_iter_scite_dicts(val))
    elif isinstance(obj, (list, tuple)):
        for item in obj:
            if isinstance(item, (dict, list, tuple)):
                found.extend(_iter_scite_dicts(item))
    return found


def extract_folio_scite_dois(folio_path: Path) -> list[str]:
    """Safely parse a Python folio file (without executing it) and return all DOIs with Scite tallies."""
    tree = ast.parse(folio_path.read_text(encoding="utf-8"), filename=str(folio_path))
    dois: list[str] = []
    seen: set[str] = set()
    for node in tree.body:
        value_node = None
        if isinstance(node, ast.Assign):
            value_node = node.value
        elif isinstance(node, ast.AnnAssign) and node.value is not None:
            value_node = node.value
        if value_node is None:
            continue
        try:
            literal = ast.literal_eval(value_node)
        except Exception:
            continue
        for parent_doi, sc in _iter_scite_dicts(literal):
            doi = str(sc.get("doi") or parent_doi or "").strip()
            if doi and doi.lower() not in seen:
                seen.add(doi.lower())
                dois.append(doi)
    return dois


def check_folio_files(
    folio_paths: list[Path],
    ledger_path: Path | str | None = None,
) -> list[str]:
    """Return a list of failure strings for any folio Scite tally DOI absent from the ledger."""
    verified = load_verified_scite_dois(ledger_path)
    failures: list[str] = []
    for fp in sorted(folio_paths):
        for doi in extract_folio_scite_dois(fp):
            if doi.lower() not in verified:
                failures.append(
                    f"FAIL FOLIO-SCITE-LEDGER-MISSING {fp.as_posix()}: "
                    f"folio prints Scite tally for DOI {doi} with no verified PASS row in cite-check-ledger.jsonl"
                )
    return failures


def run_planted_defect_check(ledger_path: Path | str | None = None) -> list[str]:
    """Positive control: create a temporary folio printing a Scite tally for an unregistered DOI."""
    with tempfile.TemporaryDirectory() as td:
        planted = Path(td) / "planted_unregistered_folio.py"
        planted.write_text(
            "FOLIO = {\n"
            "  'folio_id': 'PLANTED.01',\n"
            "  'doi': '10.9999/unregistered.defect.2026',\n"
            "  'scite': {'doi': '10.9999/unregistered.defect.2026', 'citing_publications': 12, 'supporting': 2, 'mentioning': 9, 'contrasting': 1},\n"
            "}\n",
            encoding="utf-8",
        )
        return check_folio_files([planted], ledger_path=ledger_path)


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description="Check that folio Scite tally DOIs exist in cite-check-ledger.jsonl")
    ap.add_argument("--ledger", type=Path, default=DEFAULT_LEDGER, help="Path to cite-check-ledger.jsonl")
    ap.add_argument("--folio", type=Path, action="append", default=[], help="Specific folio Python file to check")
    ap.add_argument("--folios-dir", type=Path, help="Directory of folio Python files to scan recursively")
    ap.add_argument("--planted-defect", action="store_true", help="Run positive control with an unregistered DOI (must exit 1)")
    args = ap.parse_args(argv)

    if args.planted_defect:
        failures = run_planted_defect_check(ledger_path=args.ledger)
    else:
        targets = list(args.folio)
        if args.folios_dir:
            if not args.folios_dir.is_dir():
                print(f"ERROR: --folios-dir is not an existing directory: {args.folios_dir}", file=sys.stderr)
                return 2
            targets.extend(sorted(p for p in args.folios_dir.rglob("*.py") if p.name != "__init__.py"))
        failures = check_folio_files(targets, ledger_path=args.ledger)

    for line in failures:
        print(line)
    if failures:
        print(f"SUMMARY folio_scite_ledger_failures={len(failures)}")
        return 1
    print("SUMMARY folio_scite_ledger_failures=0")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
