"""Exact Clopper-Pearson intervals and rate helpers (standard library only)."""
import math


def _log_pmf(n, k, p):
    if p <= 0.0:
        return 0.0 if k == 0 else -math.inf
    if p >= 1.0:
        return 0.0 if k == n else -math.inf
    return (math.lgamma(n + 1) - math.lgamma(k + 1) - math.lgamma(n - k + 1)
            + k * math.log(p) + (n - k) * math.log1p(-p))


def binom_cdf(k, n, p):
    """P(X <= k) for X ~ Binomial(n, p)."""
    if k < 0:
        return 0.0
    if k >= n:
        return 1.0
    return min(1.0, sum(math.exp(_log_pmf(n, i, p)) for i in range(k + 1)))


def _bisect(f, lo=0.0, hi=1.0, iters=200):
    """Root of a monotone f on [lo, hi] where f(lo) and f(hi) have opposite signs."""
    flo = f(lo)
    for _ in range(iters):
        mid = (lo + hi) / 2
        fm = f(mid)
        if (fm > 0) == (flo > 0):
            lo, flo = mid, fm
        else:
            hi = mid
    return (lo + hi) / 2


def clopper_pearson(k, n, alpha=0.05):
    """Exact two-sided (1 - alpha) interval for k successes in n trials."""
    if n <= 0:
        raise ValueError("n must be positive")
    if not 0 <= k <= n:
        raise ValueError("k must be in 0..n")
    a = alpha / 2
    if k == 0:
        lower = 0.0
    else:
        # lower: P(X >= k | p) = a, increasing in p
        lower = _bisect(lambda p: (1.0 - binom_cdf(k - 1, n, p)) - a)
    if k == n:
        upper = 1.0
    else:
        # upper: P(X <= k | p) = a, decreasing in p
        upper = _bisect(lambda p: binom_cdf(k, n, p) - a)
    return lower, upper


def rate(k, n):
    """Return (point estimate or None, lower, upper); None/None/None when n == 0."""
    if n == 0:
        return None, None, None
    lo, hi = clopper_pearson(k, n)
    return k / n, lo, hi


def fmt_rate(k, n):
    if n == 0:
        return "n/a (0)"
    p, lo, hi = rate(k, n)
    return f"{k}/{n} = {p * 100:.1f}% [{lo * 100:.1f}, {hi * 100:.1f}]"
