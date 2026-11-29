#!/usr/bin/env python3
"""Evaluation entry point for the CFTR readthrough test. THE ONLY CODE THAT LOADS CFTR READTHROUGH VALUES.

Run once, by the lead, after `done.md` is committed. Until then it is tested on synthetic workbooks only.
Writes a summary JSON with derived numbers only (no per-identifier or per-variant values) and prints
only the status and the output path.
"""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path
from typing import Any, Dict, List, Optional, Sequence

sys.path.insert(0, str(Path(__file__).resolve().parent))

import readthrough_cftr as rc  # noqa: E402


def load_cftr_items(path: str) -> List[Dict[str, Any]]:
    cols = list(rc.DRUGS) + [rc.UNTREATED]

    def gate(r: Dict[str, str]) -> bool:
        ident = r["mutation_identifier"].strip()
        return bool(ident) and rc.is_cftr_row(r["GENEINFO"], ident)

    out = []
    for row in rc.iter_table(path, rc.SEQ_COLUMNS, value_columns=cols, gate=gate):
        item = rc._seq_item(row)
        item["vals"] = {c: rc.parse_number(row[c]) for c in cols}
        out.append(item)
    return out


def run(
    workbook: str,
    out_path: str,
    n_boot: int = rc.N_BOOT,
    n_shuffles: int = 200,
    shuffle_boot: int = 500,
    check_sha: bool = True,
) -> Dict[str, Any]:
    if check_sha and rc.sha256_file(workbook) != rc.WORKBOOK_SHA256:
        raise rc.PipelineError("workbook SHA-256 does not match the pre-registered file")
    train = rc.load_training_items(workbook)
    cftr = load_cftr_items(workbook)
    summary = rc.evaluate(train, cftr, n_boot=n_boot, n_shuffles=n_shuffles, shuffle_boot=shuffle_boot)
    summary["workbook_sha256"] = rc.sha256_file(workbook)
    summary["seed"] = rc.SEED
    Path(out_path).write_text(json.dumps(summary, indent=2, sort_keys=True) + "\n", encoding="utf-8", newline="\n")
    return summary


def main(argv: Optional[Sequence[str]] = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--workbook", required=True)
    ap.add_argument("--out", required=True, help="summary JSON path (derived numbers only)")
    ap.add_argument("--confirm-done-md-committed", action="store_true",
                    help="required: the pre-registration (done.md) must be committed before this runs")
    args = ap.parse_args(argv)
    if not args.confirm_done_md_committed:
        print("refusing to run: pass --confirm-done-md-committed after done.md is committed", file=sys.stderr)
        return 2
    summary = run(args.workbook, args.out)
    print(f"status: {summary['status']}; summary written to {args.out}")
    return 0 if summary["status"] == "evaluated" else 1


if __name__ == "__main__":
    sys.exit(main())
