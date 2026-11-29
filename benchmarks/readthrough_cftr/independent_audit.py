#!/usr/bin/env python3
"""Independent re-implementation of the numerical core of the CFTR readthrough test.

Imports NOTHING from `readthrough_cftr.py` (standard library only). Different methods on purpose:
  * ridge by the normal equations on a DENSE design matrix with exact Fraction Gauss-Jordan elimination
    (the main module uses a sparse Gram matrix and floating-point partial-pivot elimination);
  * Spearman with exact Fraction average ranks and an exact Pearson numerator and denominator;
  * the paired percentile bootstrap with the same draw pattern (`rng.randrange(n)` n times per resample,
    `random.Random(seed)`) and linear-interpolation percentiles, written separately.

`python independent_audit.py --check` runs known-answer controls on built-in synthetic data.
"""
from __future__ import annotations

import math
import random
import sys
from fractions import Fraction
from typing import List, Sequence


def ridge_dense(x: Sequence[Sequence[float]], y: Sequence[float], lam: float) -> List[float]:
    """Solve (X'X + lam*D) b = X'y exactly; D is the identity except 0 for column 0 (the intercept)."""
    n, p = len(x), len(x[0])
    xf = [[Fraction(v) for v in row] for row in x]
    yf = [Fraction(v) for v in y]
    lamf = Fraction(lam)
    a = [[sum(xf[r][i] * xf[r][j] for r in range(n)) for j in range(p)] for i in range(p)]
    for i in range(1, p):
        a[i][i] += lamf
    b = [sum(xf[r][i] * yf[r] for r in range(n)) for i in range(p)]
    aug = [a[i][:] + [b[i]] for i in range(p)]
    for c in range(p):
        piv = next((r for r in range(c, p) if aug[r][c] != 0), None)
        if piv is None:
            raise ValueError("singular")
        aug[c], aug[piv] = aug[piv], aug[c]
        d = aug[c][c]
        aug[c] = [v / d for v in aug[c]]
        for r in range(p):
            if r != c and aug[r][c] != 0:
                f = aug[r][c]
                aug[r] = [v - f * w for v, w in zip(aug[r], aug[c])]
    return [float(aug[i][p]) for i in range(p)]


def _avg_ranks_exact(v: Sequence[float]) -> List[Fraction]:
    n = len(v)
    out: List[Fraction] = [Fraction(0)] * n
    for i in range(n):
        less = sum(1 for w in v if w < v[i])
        equal = sum(1 for w in v if w == v[i])
        out[i] = Fraction(2 * less + equal + 1, 2)  # mean of positions less+1 .. less+equal
    return out


def spearman_exact(x: Sequence[float], y: Sequence[float]) -> float:
    rx, ry = _avg_ranks_exact(x), _avg_ranks_exact(y)
    n = len(rx)
    mx, my = sum(rx) / n, sum(ry) / n
    num = sum((a - mx) * (b - my) for a, b in zip(rx, ry))
    dx = sum((a - mx) ** 2 for a in rx)
    dy = sum((b - my) ** 2 for b in ry)
    if dx == 0 or dy == 0:
        return float("nan")
    return float(num) / math.sqrt(float(dx) * float(dy))


def percentile_linear(sorted_vals: Sequence[float], q: float) -> float:
    h = (len(sorted_vals) - 1) * q
    f = math.floor(h)
    c = min(f + 1, len(sorted_vals) - 1)
    return sorted_vals[f] * (1 - (h - f)) + sorted_vals[c] * (h - f)


def bootstrap_interval(truth, pred_model, pred_base, n_boot: int, seed: int):
    n = len(truth)
    rng = random.Random(seed)
    kept = []
    for _ in range(n_boot):
        pick = [rng.randrange(n) for _ in range(n)]
        t = [truth[i] for i in pick]
        a = spearman_exact(t, [pred_model[i] for i in pick])
        b = spearman_exact(t, [pred_base[i] for i in pick])
        d = a - b
        if not math.isnan(d):
            kept.append(d)
    kept.sort()
    return percentile_linear(kept, 0.025), percentile_linear(kept, 0.975), len(kept)


def check() -> int:
    ok = True

    def expect(name, cond):
        nonlocal ok
        print(("PASS " if cond else "FAIL ") + name)
        ok = ok and cond

    # ridge: lam = 0 recovers an exact line; heavy ridge shrinks the slope but not the intercept
    x = [[1, 0], [1, 1], [1, 2], [1, 3]]
    y = [1, 3, 5, 7]
    b0 = ridge_dense(x, y, 0.0)
    expect("ridge lam=0 recovers y = 1 + 2x", abs(b0[0] - 1) < 1e-12 and abs(b0[1] - 2) < 1e-12)
    b1 = ridge_dense(x, y, 1e6)
    expect("ridge lam=1e6 shrinks the slope toward 0", abs(b1[1]) < 1e-3 and b1[0] > 3.9)
    # Spearman known answers
    expect("spearman of a monotone pair is 1", abs(spearman_exact([1, 2, 3, 4], [10, 20, 35, 99]) - 1) < 1e-15)
    expect("spearman of a reversed pair is -1", abs(spearman_exact([1, 2, 3, 4], [4, 3, 2, 1]) + 1) < 1e-15)
    expect("spearman with ties: [1,1,2] vs [1,2,3] = sqrt(3)/2", abs(spearman_exact([1, 1, 2], [1, 2, 3]) - math.sqrt(3) / 2) < 1e-12)
    expect("spearman with a constant side is nan", math.isnan(spearman_exact([1, 1, 1], [1, 2, 3])))
    # bootstrap: a perfect model against a constant-free reversed baseline gives a clearly positive interval
    truth = list(range(30))
    lo, hi, m = bootstrap_interval(truth, truth, truth[::-1], 200, 7)
    expect("bootstrap: perfect model vs reversed baseline has lower bound above 0", lo > 0 and m > 0)
    return 0 if ok else 1


if __name__ == "__main__":
    if "--check" in sys.argv[1:]:
        sys.exit(check())
    print(__doc__)
    sys.exit(0)
