#!/usr/bin/env python3
"""Stop-codon context vs. stop identity + the +4 nucleotide: pipeline for the CFTR readthrough test.

Pre-registered in `done.md` of this folder. Standard library only.

Hard rule of the build phase: nothing in this module can read or print a CFTR readthrough value.
  * `iter_table` is a generic xlsx reader; the loaders in this module only ever call it with
    sequence columns (`load_sequence_rows`) or with a gate that excludes CFTR rows
    (`load_training_items`). The loader that reads CFTR values lives in `run_evaluation.py`.
  * `evaluate` receives records that the caller already loaded and returns derived numbers only.
  * The command line (`align`, `audit`, `floor`) prints counts and training-set summaries only.
"""
from __future__ import annotations

import argparse
import hashlib
import math
import random
import re
import sys
import zipfile
import xml.etree.ElementTree as ET
from pathlib import Path
from typing import Any, Callable, Dict, Iterator, List, Optional, Sequence, Tuple

SHEET = "Supp_Table 3"
WORKBOOK_SHA256 = "83b4661d839e7450abb3a4266a0dc7e94260fd100f9a6efcc6e2bd77683a5b64"
SEED = 20261129
LAMBDA_GRID = (0.1, 1.0, 10.0, 100.0, 1000.0)
CV_FOLDS = 5
N_BOOT = 10000
KMER = 12
MIN_TREATED_TRAIN = 6
MIN_CFTR_UNITS = 60
MAX_ALIGN_FAIL_FRACTION = 0.01
SANITY_MIN_GAIN = 0.02  # baseline grouped-CV MSE must be at least 2% below the intercept-only MSE

DRUGS = ("FUr", "Gentamicin", "CC90009", "G418", "Clitocine", "DAP", "SJ6986", "SRI")
UNTREATED = "Untreated"
SEQ_COLUMNS = ("nt_seq", "GENEINFO", "mutation_identifier", "stop_type", "down_123nt", "up_123nt")

STOP_INDEX = 72  # 0-based index of the first base of the stop codon in nt_seq (checked by `align`)
STOPS = ("TGA", "TAG", "TAA")
BASES = "ACGT"
UPSTREAM_POSITIONS = tuple(range(-9, 0))  # -9 .. -1
DOWNSTREAM_POSITIONS = tuple(range(5, 13))  # +5 .. +12
EXTRA_POSITIONS = UPSTREAM_POSITIONS + DOWNSTREAM_POSITIONS
N_COLS_BASELINE = 1 + len(STOPS) + len(BASES)  # intercept, stop (3), +4 nucleotide (4)
N_COLS_MODEL = N_COLS_BASELINE + 4 * len(EXTRA_POSITIONS)


class PipelineError(Exception):
    pass


# ---------------------------------------------------------------- xlsx reader

_NS = {
    "m": "http://schemas.openxmlformats.org/spreadsheetml/2006/main",
    "r": "http://schemas.openxmlformats.org/officeDocument/2006/relationships",
}


def _col_index(ref: str) -> int:
    n = 0
    for ch in re.match(r"[A-Z]+", ref).group(0):
        n = n * 26 + ord(ch) - 64
    return n - 1


def _sheet_member(zf: zipfile.ZipFile, sheet: str) -> str:
    wb = ET.fromstring(zf.read("xl/workbook.xml"))
    rels = {r.get("Id"): r.get("Target") for r in ET.fromstring(zf.read("xl/_rels/workbook.xml.rels"))}
    for s in wb.find("m:sheets", _NS):
        if s.get("name") == sheet:
            target = rels[s.get("{%s}id" % _NS["r"])]
            return "xl/" + target.lstrip("/").replace("xl/", "", 1)
    raise PipelineError(f"sheet {sheet!r} not found")


def _shared_strings(zf: zipfile.ZipFile) -> List[str]:
    out: List[str] = []
    if "xl/sharedStrings.xml" not in zf.namelist():
        return out
    with zf.open("xl/sharedStrings.xml") as fh:
        for _, el in ET.iterparse(fh):
            if el.tag.endswith("}si"):
                out.append("".join(t.text or "" for t in el.iter() if t.tag.endswith("}t")))
                el.clear()
    return out


def _row_cells(row: ET.Element, shared: List[str]) -> Dict[int, str]:
    cells: Dict[int, str] = {}
    for c in row:
        if not c.tag.endswith("}c"):
            continue
        t = c.get("t")
        v = c.find("m:v", _NS)
        if t == "s" and v is not None:
            text = shared[int(v.text)]
        elif t == "inlineStr":
            text = "".join(x.text or "" for x in c.iter() if x.tag.endswith("}t"))
        else:
            text = v.text if (v is not None and v.text is not None) else ""
        cells[_col_index(c.get("r"))] = text
    return cells


def iter_table(
    path: str,
    columns: Sequence[str],
    sheet: str = SHEET,
    value_columns: Sequence[str] = (),
    gate: Optional[Callable[[Dict[str, str]], bool]] = None,
) -> Iterator[Dict[str, str]]:
    """Yield one dict per data row.

    `columns` are always read. `value_columns` are read only for rows where `gate(row)` is true, and
    rows where `gate` is false are skipped entirely, so a caller that gates on gene never holds the
    values of the excluded rows.
    """
    with zipfile.ZipFile(path) as zf:
        shared = _shared_strings(zf)
        member = _sheet_member(zf, sheet)
        header: Optional[Dict[str, int]] = None
        with zf.open(member) as fh:
            for _, el in ET.iterparse(fh):
                if not el.tag.endswith("}row"):
                    continue
                cells = _row_cells(el, shared)
                el.clear()
                if header is None:
                    header = {name: i for i, name in cells.items() if name}
                    for need in list(columns) + list(value_columns):
                        if need not in header:
                            raise PipelineError(f"column {need!r} not in header")
                    continue
                row = {name: cells.get(header[name], "") for name in columns}
                if gate is not None and not gate(row):
                    continue
                for name in value_columns:
                    row[name] = cells.get(header[name], "")
                yield row


def sha256_file(path: str) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for block in iter(lambda: fh.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def parse_number(text: Any) -> Optional[float]:
    """Text-stored numbers; anything that does not parse to a finite float is missing."""
    if text is None:
        return None
    try:
        v = float(str(text).strip())
    except ValueError:
        return None
    return v if math.isfinite(v) else None


# ---------------------------------------------------------------- rows and keys


def is_cftr_row(gene: str, ident: str) -> bool:
    """The rule that defines the held-out set: GENEINFO exactly CFTR, or an identifier starting CFTR_."""
    return gene.strip() == "CFTR" or ident.strip().startswith("CFTR_")


def _seq_item(row: Dict[str, str]) -> Dict[str, Any]:
    return {
        "gene": row["GENEINFO"].strip(),
        "id": row["mutation_identifier"].strip(),
        "seq": row["nt_seq"].strip().upper(),
        "stop": row["stop_type"].strip().upper(),
        "down": row["down_123nt"].strip().upper(),
        "up": row["up_123nt"].strip().upper(),
    }


def load_sequence_rows(path: str) -> List[Dict[str, Any]]:
    """Sequence and identifier columns only, measured rows only (non-empty mutation_identifier)."""
    out = []
    for row in iter_table(path, SEQ_COLUMNS):
        if row["mutation_identifier"].strip():
            out.append(_seq_item(row))
    return out


def load_training_items(path: str) -> List[Dict[str, Any]]:
    """Non-CFTR rows with their readthrough values. CFTR rows are skipped before values are read."""
    cols = list(DRUGS) + [UNTREATED]

    def gate(r: Dict[str, str]) -> bool:
        ident = r["mutation_identifier"].strip()
        return bool(ident) and not is_cftr_row(r["GENEINFO"], ident) and "CFTR" not in r["GENEINFO"].upper() and "ABCC7" not in r["GENEINFO"].upper()

    out = []
    for row in iter_table(path, SEQ_COLUMNS, value_columns=cols, gate=gate):
        item = _seq_item(row)
        item["vals"] = {c: parse_number(row[c]) for c in cols}
        out.append(item)
    return out


# ---------------------------------------------------------------- alignment


def row_alignment(item: Dict[str, Any], stop_index: int = STOP_INDEX) -> Dict[str, bool]:
    s = item["seq"]
    ok_len = len(s) >= stop_index + 3 + max(DOWNSTREAM_POSITIONS) - 3 and stop_index >= -min(UPSTREAM_POSITIONS)
    return {
        "length": ok_len,
        "stop": s[stop_index:stop_index + 3] == item["stop"],
        "down": s[stop_index + 3:stop_index + 6] == item["down"],
        "up": s[stop_index - 3:stop_index] == item["up"],
    }


def row_aligned(item: Dict[str, Any], stop_index: int = STOP_INDEX) -> bool:
    return all(row_alignment(item, stop_index).values())


def detect_stop_index(items: Sequence[Dict[str, Any]]) -> Tuple[int, int]:
    """Index at which the stated stop codon sits in the most rows; returns (index, rows there)."""
    counts: Dict[int, int] = {}
    for it in items:
        s, st = it["seq"], it["stop"]
        for i in range(len(s) - 2):
            if s[i:i + 3] == st:
                counts[i] = counts.get(i, 0) + 1
    if not counts:
        raise PipelineError("no stop codon found in any row")
    best = max(counts, key=lambda k: (counts[k], -k))
    return best, counts[best]


def alignment_report(items: Sequence[Dict[str, Any]]) -> Dict[str, Any]:
    idx, at_idx = detect_stop_index(items)
    fails = {"length": 0, "stop": 0, "down": 0, "up": 0}
    failing_rows = 0
    lengths: Dict[int, int] = {}
    for it in items:
        lengths[len(it["seq"])] = lengths.get(len(it["seq"]), 0) + 1
        a = row_alignment(it, idx)
        for k, v in a.items():
            if not v:
                fails[k] += 1
        if not all(a.values()):
            failing_rows += 1
    n = len(items)
    cftr = [it for it in items if is_cftr_row(it["gene"], it["id"])]
    return {
        "measured_rows": n,
        "stop_index": idx,
        "rows_with_stop_at_index": at_idx,
        "expected_stop_index": STOP_INDEX,
        "failing_rows": failing_rows,
        "failing_fraction": (failing_rows / n) if n else 0.0,
        "fail_by_check": fails,
        "sequence_lengths": dict(sorted(lengths.items())),
        "cftr_rows": len(cftr),
        "cftr_distinct_identifiers": len({it["id"] for it in cftr}),
        "passed": bool(n) and idx == STOP_INDEX and failing_rows / n <= MAX_ALIGN_FAIL_FRACTION,
    }


# ---------------------------------------------------------------- features (sparse one-hot)


def encode(item: Dict[str, Any], model: bool, stop_index: int = STOP_INDEX) -> List[int]:
    """Indices of the active columns (all columns are 0/1). Column 0 is the intercept."""
    s = item["seq"]
    act = [0]
    if item["stop"] not in STOPS:
        raise PipelineError("unknown stop type")
    act.append(1 + STOPS.index(item["stop"]))
    b4 = s[stop_index + 3]
    if b4 in BASES:
        act.append(1 + len(STOPS) + BASES.index(b4))
    if model:
        base = N_COLS_BASELINE
        for j, pos in enumerate(EXTRA_POSITIONS):
            i = stop_index + pos if pos < 0 else stop_index + pos - 1
            ch = s[i]
            if ch in BASES:
                act.append(base + 4 * j + BASES.index(ch))
    return act


# ---------------------------------------------------------------- linear algebra


def solve_linear(a: List[List[float]], b: List[float]) -> List[float]:
    """Gaussian elimination with partial pivoting."""
    n = len(b)
    m = [row[:] + [b[i]] for i, row in enumerate(a)]
    for c in range(n):
        piv = max(range(c, n), key=lambda r: abs(m[r][c]))
        if abs(m[piv][c]) < 1e-12:
            raise PipelineError("singular system")
        m[c], m[piv] = m[piv], m[c]
        pr = m[c]
        for r in range(c + 1, n):
            f = m[r][c] / pr[c]
            if f:
                rr = m[r]
                for k in range(c, n + 1):
                    rr[k] -= f * pr[k]
    x = [0.0] * n
    for r in range(n - 1, -1, -1):
        s = m[r][n] - sum(m[r][k] * x[k] for k in range(r + 1, n))
        x[r] = s / m[r][r]
    return x


def gram(rows: Sequence[Sequence[int]], y: Sequence[float], ncols: int, which: Sequence[int]) -> Tuple[List[List[float]], List[float]]:
    xtx = [[0.0] * ncols for _ in range(ncols)]
    xty = [0.0] * ncols
    for i in which:
        nz = rows[i]
        yi = y[i]
        for a in nz:
            row = xtx[a]
            xty[a] += yi
            for b in nz:
                row[b] += 1.0
    return xtx, xty


def ridge_from_gram(xtx: List[List[float]], xty: List[float], lam: float) -> List[float]:
    n = len(xty)
    a = [row[:] for row in xtx]
    for i in range(1, n):  # intercept (column 0) is not penalized
        a[i][i] += lam
    return solve_linear(a, xty)


def ridge_fit(rows: Sequence[Sequence[int]], y: Sequence[float], ncols: int, lam: float) -> List[float]:
    xtx, xty = gram(rows, y, ncols, range(len(rows)))
    return ridge_from_gram(xtx, xty, lam)


def predict(beta: Sequence[float], rows: Sequence[Sequence[int]]) -> List[float]:
    return [sum(beta[j] for j in nz) for nz in rows]


def grouped_folds(groups: Sequence[str], k: int = CV_FOLDS, seed: int = SEED) -> List[int]:
    uniq = sorted(set(groups))
    if len(uniq) < k:
        raise PipelineError("fewer groups than folds")
    rng = random.Random(seed)
    rng.shuffle(uniq)
    fold_of = {g: i % k for i, g in enumerate(uniq)}
    return [fold_of[g] for g in groups]


def _sub_gram(total: Tuple[List[List[float]], List[float]], held: Tuple[List[List[float]], List[float]]):
    xtx = [[a - b for a, b in zip(ra, rb)] for ra, rb in zip(total[0], held[0])]
    xty = [a - b for a, b in zip(total[1], held[1])]
    return xtx, xty


def cv_select_lambda(
    rows: Sequence[Sequence[int]],
    y: Sequence[float],
    groups: Sequence[str],
    ncols: int,
    grid: Sequence[float] = LAMBDA_GRID,
    k: int = CV_FOLDS,
    seed: int = SEED,
) -> Tuple[float, Dict[float, float], float]:
    """Grouped k-fold CV on MSE; ties go to the larger lambda. Returns (lambda, mse by lambda, null mse)."""
    n = len(rows)
    folds = grouped_folds(groups, k, seed)
    members = [[i for i in range(n) if folds[i] == f] for f in range(k)]
    total = gram(rows, y, ncols, range(n))
    held = [gram(rows, y, ncols, members[f]) for f in range(k)]
    train_grams = [_sub_gram(total, held[f]) for f in range(k)]
    mse: Dict[float, float] = {}
    for lam in grid:
        sse = 0.0
        for f in range(k):
            beta = ridge_from_gram(train_grams[f][0], train_grams[f][1], lam)
            for i in members[f]:
                sse += (sum(beta[j] for j in rows[i]) - y[i]) ** 2
        mse[lam] = sse / n
    best = None
    for lam in sorted(grid):
        if best is None or mse[lam] <= mse[best] + 1e-12 * (1.0 + abs(mse[best])):
            best = lam
    null_sse = 0.0
    for f in range(k):
        tr = [i for i in range(n) if folds[i] != f]
        mu = sum(y[i] for i in tr) / len(tr)
        null_sse += sum((y[i] - mu) ** 2 for i in members[f])
    return best, mse, null_sse / n


# ---------------------------------------------------------------- statistics


def average_ranks(values: Sequence[float]) -> List[float]:
    order = sorted(range(len(values)), key=lambda i: values[i])
    ranks = [0.0] * len(values)
    i = 0
    while i < len(order):
        j = i
        while j + 1 < len(order) and values[order[j + 1]] == values[order[i]]:
            j += 1
        r = (i + j) / 2.0 + 1.0
        for k in range(i, j + 1):
            ranks[order[k]] = r
        i = j + 1
    return ranks


def spearman(x: Sequence[float], y: Sequence[float]) -> float:
    """Pearson correlation of average ranks; nan if either side is constant."""
    rx, ry = average_ranks(x), average_ranks(y)
    n = len(rx)
    mx, my = sum(rx) / n, sum(ry) / n
    sxy = sum((a - mx) * (b - my) for a, b in zip(rx, ry))
    sxx = sum((a - mx) ** 2 for a in rx)
    syy = sum((b - my) ** 2 for b in ry)
    if sxx == 0 or syy == 0:
        return float("nan")
    return sxy / math.sqrt(sxx * syy)


def tie_share(values: Sequence[float]) -> float:
    """Share of values that equal at least one other value."""
    counts: Dict[float, int] = {}
    for v in values:
        counts[v] = counts.get(v, 0) + 1
    return sum(c for c in counts.values() if c > 1) / len(values) if values else 0.0


def percentile(sorted_vals: Sequence[float], q: float) -> float:
    pos = q * (len(sorted_vals) - 1)
    lo = int(math.floor(pos))
    hi = min(lo + 1, len(sorted_vals) - 1)
    return sorted_vals[lo] + (pos - lo) * (sorted_vals[hi] - sorted_vals[lo])


def bootstrap_difference(
    truth: Sequence[float],
    pred_model: Sequence[float],
    pred_base: Sequence[float],
    n_boot: int = N_BOOT,
    seed: int = SEED,
) -> Dict[str, Any]:
    """Paired percentile bootstrap of spearman(model) - spearman(baseline) over units (identifiers)."""
    n = len(truth)
    point_m, point_b = spearman(truth, pred_model), spearman(truth, pred_base)
    rng = random.Random(seed)
    diffs: List[float] = []
    skipped = 0
    for _ in range(n_boot):
        idx = [rng.randrange(n) for _ in range(n)]
        t = [truth[i] for i in idx]
        d = spearman(t, [pred_model[i] for i in idx]) - spearman(t, [pred_base[i] for i in idx])
        if math.isnan(d):
            skipped += 1
        else:
            diffs.append(d)
    diffs.sort()
    if not diffs:
        raise PipelineError("no valid bootstrap resamples")
    lo, hi = percentile(diffs, 0.025), percentile(diffs, 0.975)
    below = sum(1 for d in diffs if d <= 0)
    above = sum(1 for d in diffs if d >= 0)
    p = min(1.0, 2.0 * (min(below, above) + 1) / (len(diffs) + 1))
    return {
        "spearman_model": point_m,
        "spearman_baseline": point_b,
        "difference": point_m - point_b,
        "ci_low": lo,
        "ci_high": hi,
        "resamples": n_boot,
        "resamples_skipped_undefined": skipped,
        "bootstrap_p_two_sided": p,
    }


def verdict_from_interval(lo: float, hi: float) -> str:
    if hi < 0:
        return "refuted"
    if lo > 0:
        return "supported"
    return "inconclusive"


def holm_adjust(pvals: Sequence[float]) -> List[float]:
    m = len(pvals)
    order = sorted(range(m), key=lambda i: pvals[i])
    adj = [0.0] * m
    running = 0.0
    for rank, i in enumerate(order):
        running = max(running, min(1.0, (m - rank) * pvals[i]))
        adj[i] = running
    return adj


# ---------------------------------------------------------------- leakage audit


def kmers(seq: str, k: int = KMER) -> set:
    s = seq.upper()
    return {s[i:i + k] for i in range(len(s) - k + 1)}


def leakage_audit(train: Sequence[Dict[str, Any]], cftr: Sequence[Dict[str, Any]], k: int = KMER) -> Dict[str, Any]:
    """Sequence and key checks only. `drop` lists the training rows sharing a k-mer with any CFTR sequence."""
    cftr_kmers: set = set()
    for it in cftr:
        cftr_kmers |= kmers(it["seq"], k)
    cftr_keys = {(it["gene"], it["id"]) for it in cftr}
    overlaps: List[int] = []
    drop: List[int] = []
    gene_flags = 0
    key_flags = 0
    for i, it in enumerate(train):
        g = it["gene"].upper()
        if "CFTR" in g or "ABCC7" in g or it["id"].upper().startswith("CFTR_"):
            gene_flags += 1
        if (it["gene"], it["id"]) in cftr_keys:
            key_flags += 1
        shared = len(kmers(it["seq"], k) & cftr_kmers)
        if shared:
            overlaps.append(shared)
            drop.append(i)
    overlaps_sorted = sorted(overlaps)
    flags = []
    if gene_flags:
        flags.append("training rows with CFTR or ABCC7 label")
    if key_flags:
        flags.append("training key equals a CFTR key")
    return {
        "kmer": k,
        "training_rows": len(train),
        "cftr_rows": len(cftr),
        "rows_dropped_by_kmer_rule": len(drop),
        "overlap_per_dropped_row": {
            "min": overlaps_sorted[0] if overlaps_sorted else 0,
            "median": percentile(overlaps_sorted, 0.5) if overlaps_sorted else 0,
            "max": overlaps_sorted[-1] if overlaps_sorted else 0,
        },
        "training_rows_with_cftr_or_abcc7_label": gene_flags,
        "training_keys_equal_to_cftr_keys": key_flags,
        "flags": flags,
        "passed": not flags,
        "drop_indices": drop,
    }


# ---------------------------------------------------------------- evaluation


def _mean_sd(vals: Sequence[float]) -> Tuple[float, float]:
    n = len(vals)
    if n < 2:
        raise PipelineError("too few values to standardize")
    m = sum(vals) / n
    sd = math.sqrt(sum((v - m) ** 2 for v in vals) / (n - 1))
    if sd == 0:
        raise PipelineError("zero standard deviation")
    return m, sd


def standardization(train: Sequence[Dict[str, Any]]) -> Dict[str, Tuple[float, float]]:
    stats = {}
    for c in list(DRUGS) + [UNTREATED]:
        stats[c] = _mean_sd([it["vals"][c] for it in train if it["vals"].get(c) is not None])
    return stats


def _z(v: float, st: Tuple[float, float]) -> float:
    return (v - st[0]) / st[1]


def training_table(train: Sequence[Dict[str, Any]], stats: Dict[str, Tuple[float, float]]):
    """Collapse to one unit per (GENEINFO, mutation_identifier) with the mean primary outcome."""
    groups: Dict[Tuple[str, str], Dict[str, Any]] = {}
    for it in train:
        present = [_z(it["vals"][d], stats[d]) for d in DRUGS if it["vals"].get(d) is not None]
        if len(present) < MIN_TREATED_TRAIN:
            continue
        key = (it["gene"], it["id"])
        g = groups.setdefault(key, {"item": it, "ys": []})
        g["ys"].append(sum(present) / len(present))
    keys = sorted(groups)
    items = [groups[k]["item"] for k in keys]
    y = [sum(groups[k]["ys"]) / len(groups[k]["ys"]) for k in keys]
    genes = [k[0] for k in keys]
    return items, y, genes


def sanity_floor(train: Sequence[Dict[str, Any]], k: int = CV_FOLDS, seed: int = SEED) -> Dict[str, Any]:
    """Pipeline sanity floor: the baseline's grouped-CV MSE must be at least 2% below the intercept-only MSE."""
    stats = standardization(train)
    items, y, genes = training_table(train, stats)
    rows = [encode(it, False) for it in items]
    lam, mse, null = cv_select_lambda(rows, y, genes, N_COLS_BASELINE, k=k, seed=seed)
    best = mse[lam]
    return {
        "units": len(items),
        "lambda_baseline": lam,
        "cv_mse_baseline": best,
        "cv_mse_intercept_only": null,
        "relative_gain": 1.0 - best / null,
        "passed": best <= (1.0 - SANITY_MIN_GAIN) * null,
    }


def collapse_cftr(cftr: Sequence[Dict[str, Any]], stats: Dict[str, Tuple[float, float]]):
    """One unit per CFTR identifier; only rows with all eight treated values count."""
    units: Dict[str, Dict[str, Any]] = {}
    for it in cftr:
        if any(it["vals"].get(d) is None for d in DRUGS):
            continue
        z = {d: _z(it["vals"][d], stats[d]) for d in DRUGS}
        u = units.setdefault(it["id"], {"item": it, "rows": []})
        u["rows"].append({
            "drugs": z,
            "primary": sum(z.values()) / len(DRUGS),
            "untreated": _z(it["vals"][UNTREATED], stats[UNTREATED]) if it["vals"].get(UNTREATED) is not None else None,
        })
    return units


def _avg(xs: Sequence[float]) -> float:
    return sum(xs) / len(xs)


def _compare(truth, pm, pb, n_boot, seed):
    r = bootstrap_difference(truth, pm, pb, n_boot, seed)
    r["verdict"] = verdict_from_interval(r["ci_low"], r["ci_high"])
    return r


def shuffle_control(truth, pm, pb, n_shuffles=200, n_boot=500, seed=SEED) -> Dict[str, Any]:
    """Permute the outcome labels across identifiers (predictions fixed) and re-run the test."""
    rng = random.Random(seed)
    t = list(truth)
    supported = ahead = 0
    for s in range(n_shuffles):
        rng.shuffle(t)
        r = bootstrap_difference(t, pm, pb, n_boot, seed + 1 + s)
        if r["ci_low"] > 0:
            supported += 1
        if r["difference"] > 0:
            ahead += 1
    return {
        "shuffles": n_shuffles,
        "bootstrap_resamples_per_shuffle": n_boot,
        "fraction_supported": supported / n_shuffles,
        "fraction_model_point_ahead": ahead / n_shuffles,
    }


def evaluate(
    train: Sequence[Dict[str, Any]],
    cftr: Sequence[Dict[str, Any]],
    n_boot: int = N_BOOT,
    n_shuffles: int = 200,
    shuffle_boot: int = 500,
    seed: int = SEED,
) -> Dict[str, Any]:
    """Full pre-registered analysis. Records carry gene, id, seq, stop, down, up and vals.

    Returns derived numbers only (no per-identifier values). Prints nothing.
    """
    out: Dict[str, Any] = {"status": "could_not_test", "reasons": []}

    def stop(reason: str) -> Dict[str, Any]:
        out["reasons"].append(reason)
        return out

    # alignment (all rows handed in)
    allrows = list(train) + list(cftr)
    al = alignment_report(allrows)
    out["alignment"] = {k: al[k] for k in ("measured_rows", "stop_index", "failing_rows", "failing_fraction", "passed")}
    if not al["passed"]:
        return stop("alignment check failed")
    train = [it for it in train if row_aligned(it, al["stop_index"])]
    cftr = [it for it in cftr if row_aligned(it, al["stop_index"])]

    # leakage audit
    la = leakage_audit(train, cftr)
    out["leakage_audit"] = {k: v for k, v in la.items() if k != "drop_indices"}
    if not la["passed"]:
        return stop("leakage audit failed: " + "; ".join(la["flags"]))
    drop = set(la["drop_indices"])
    train = [it for i, it in enumerate(train) if i not in drop]

    # sanity floor
    floor = sanity_floor(train, seed=seed)
    out["sanity_floor"] = floor
    if not floor["passed"]:
        return stop("sanity floor failed")

    stats = standardization(train)
    items, y, genes = training_table(train, stats)
    out["training_units"] = len(items)
    rows_b = [encode(it, False) for it in items]
    rows_m = [encode(it, True) for it in items]
    lam_b, mse_b, _ = cv_select_lambda(rows_b, y, genes, N_COLS_BASELINE, seed=seed)
    lam_m, mse_m, null = cv_select_lambda(rows_m, y, genes, N_COLS_MODEL, seed=seed)
    out["ridge"] = {
        "lambda_baseline": lam_b,
        "lambda_model": lam_m,
        "cv_mse_baseline": mse_b[lam_b],
        "cv_mse_model": mse_m[lam_m],
        "cv_mse_intercept_only": null,
    }
    beta_b = ridge_fit(rows_b, y, N_COLS_BASELINE, lam_b)
    beta_m = ridge_fit(rows_m, y, N_COLS_MODEL, lam_m)

    # CFTR units
    units = collapse_cftr(cftr, stats)
    out["cftr_units"] = len(units)
    if len(units) < MIN_CFTR_UNITS:
        return stop(f"fewer than {MIN_CFTR_UNITS} CFTR identifiers with all eight treated values")
    ids = sorted(units)
    pm = predict(beta_m, [encode(units[i]["item"], True) for i in ids])
    pb = predict(beta_b, [encode(units[i]["item"], False) for i in ids])
    primary = [_avg([r["primary"] for r in units[i]["rows"]]) for i in ids]

    out["status"] = "evaluated"
    out["primary"] = _compare(primary, pm, pb, n_boot, seed)
    out["primary"]["ties"] = {
        "outcome": tie_share(primary),
        "model_predictions": tie_share(pm),
        "baseline_predictions": tie_share(pb),
    }
    out["verdict"] = out["primary"]["verdict"]

    # secondary (descriptive only)
    sec: Dict[str, Any] = {}
    per_drug = {}
    for d in DRUGS:
        per_drug[d] = _compare([_avg([r["drugs"][d] for r in units[i]["rows"]]) for i in ids], pm, pb, n_boot, seed)
    adj = holm_adjust([per_drug[d]["bootstrap_p_two_sided"] for d in DRUGS])
    for d, a in zip(DRUGS, adj):
        per_drug[d]["holm_adjusted_p"] = a
    sec["per_drug"] = per_drug
    have_u = [i for i in ids if all(r["untreated"] is not None for r in units[i]["rows"])]
    if len(have_u) >= 2:
        idx = [ids.index(i) for i in have_u]
        u_vals = [_avg([r["untreated"] for r in units[i]["rows"]]) for i in have_u]
        pm_u, pb_u = [pm[j] for j in idx], [pb[j] for j in idx]
        sec["untreated"] = _compare(u_vals, pm_u, pb_u, n_boot, seed)
        sec["untreated"]["units"] = len(have_u)
        diff_vals = [primary[j] - u for j, u in zip(idx, u_vals)]
        sec["mean_minus_untreated"] = _compare(diff_vals, pm_u, pb_u, n_boot, seed)
        sec["mean_minus_untreated"]["units"] = len(have_u)
    sec["note"] = "descriptive only; treated and untreated readthrough are probably correlated; not a gate"
    out["secondary"] = sec

    # descriptive: repeated CFTR rows that disagree (derived summary only)
    reps = [units[i]["rows"] for i in ids if len(units[i]["rows"]) > 1]
    spreads = [max(r["primary"] for r in rr) - min(r["primary"] for r in rr) for rr in reps]
    out["cftr_repeat_rows"] = {
        "identifiers_with_repeats": len(reps),
        "identifiers_disagreeing": sum(1 for s in spreads if s > 1e-12),
        "max_spread_standardized_units": max(spreads) if spreads else 0.0,
        "mean_spread_standardized_units": _avg(spreads) if spreads else 0.0,
    }

    out["shuffled_labels_control"] = shuffle_control(primary, pm, pb, n_shuffles, shuffle_boot, seed)
    return out


# ---------------------------------------------------------------- command line


def _cmd_align(args) -> int:
    rows = load_sequence_rows(args.workbook)
    rep = alignment_report(rows)
    print(f"measured rows: {rep['measured_rows']}")
    print(f"stop codon index (0-based) in nt_seq: {rep['stop_index']} (expected {rep['expected_stop_index']}); rows with the stated stop there: {rep['rows_with_stop_at_index']}")
    print(f"failing rows: {rep['failing_rows']} ({rep['failing_fraction']:.4%}); by check: {rep['fail_by_check']}")
    print(f"sequence lengths: {rep['sequence_lengths']}")
    print(f"CFTR rows: {rep['cftr_rows']}; distinct CFTR identifiers: {rep['cftr_distinct_identifiers']}")
    print("alignment check:", "PASS" if rep["passed"] else "FAIL")
    return 0 if rep["passed"] else 1


def _cmd_audit(args) -> int:
    rows = load_sequence_rows(args.workbook)
    cftr = [r for r in rows if is_cftr_row(r["gene"], r["id"])]
    train = [r for r in rows if not is_cftr_row(r["gene"], r["id"])]
    rep = leakage_audit(train, cftr)
    print(f"training rows: {rep['training_rows']}; CFTR rows: {rep['cftr_rows']}")
    print(f"training rows dropped by the {rep['kmer']}-mer rule: {rep['rows_dropped_by_kmer_rule']}; overlap per dropped row (shared {rep['kmer']}-mers): {rep['overlap_per_dropped_row']}")
    print(f"training rows with a CFTR or ABCC7 label: {rep['training_rows_with_cftr_or_abcc7_label']}")
    print(f"training keys equal to a CFTR key: {rep['training_keys_equal_to_cftr_keys']}")
    print("leakage audit:", "PASS" if rep["passed"] else "FAIL: " + "; ".join(rep["flags"]))
    return 0 if rep["passed"] else 1


def _cmd_floor(args) -> int:
    """Sanity floor on non-CFTR training rows only (CFTR rows are never read with values)."""
    train = load_training_items(args.workbook)
    rep = sanity_floor(train)
    for k, v in rep.items():
        print(f"{k}: {v}")
    return 0 if rep["passed"] else 1


def main(argv: Optional[Sequence[str]] = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    for name, fn, helptext in (
        ("align", _cmd_align, "sequence-only alignment check and counts"),
        ("audit", _cmd_audit, "sequence-and-key leakage audit (counts only)"),
        ("floor", _cmd_floor, "sanity floor on non-CFTR training rows (no CFTR values read)"),
    ):
        p = sub.add_parser(name, help=helptext)
        p.add_argument("--workbook", required=True)
        p.set_defaults(fn=fn)
    args = ap.parse_args(argv)
    return args.fn(args)


if __name__ == "__main__":
    sys.exit(main())
