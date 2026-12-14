"""Hankel thresholds s_r: where lambda_min(H_r(s)) changes sign (bisection with a cache).

By the Hankel characterization of Lambda, if H_r(s) is not PSD then Xi_s has a nonreal zero,
hence s < Lambda_* (Lambda_* = Lambda/4).  Floating point only, not a rigorous certificate.
"""
import mpmath as mp
from .kernel import power_sums
from .hankel import min_eig

_cache = {}


def _p(s, K):
    key = (mp.nstr(s, 30), K, mp.mp.dps)
    if key not in _cache:
        _cache[key] = power_sums(s, K)
    return _cache[key]


def lam(s, r, K):
    return min_eig(_p(mp.mpf(s), K), r)


def hankel_threshold(r, lo, hi, iters=14, K=None):
    """Bisection for the sign change of lambda_min(H_r(s)) on [lo, hi]; needs lam(lo)<0<lam(hi)."""
    K = K or 2 * r + 2
    lo = mp.mpf(lo); hi = mp.mpf(hi)
    if not (lam(lo, r, K) < 0 < lam(hi, r, K)):
        raise ValueError("bracket does not change sign for r=%d" % r)
    for _ in range(iters):
        mid = (lo + hi) / 2
        if lam(mid, r, K) < 0:
            lo = mid
        else:
            hi = mid
    return lo, hi
