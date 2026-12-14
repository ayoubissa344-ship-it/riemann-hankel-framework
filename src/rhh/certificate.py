"""Conditional positivity certificates for Hankel matrices built from p_k.

Logic (all steps are exact mathematics once the input enclosure is granted):

  1.  Enclosure:  |p_k - p~_k| <= eps_k   (eps_k estimated from two independent routes
      and a precision doubling; this is the ONLY non-rigorous input).
  2.  Weyl:       lambda_min(H) >= lambda_min(H~) - ||E||_2 >= lambda_min(H~) - ||E||_F,
      where E_ij = eps_{i+j+shift}.  If the right side is > 0, H is positive definite.

So the output is a *conditional* certificate: rigorous given the enclosure of step 1.
Replacing step 1 by Arb/ball arithmetic (python-flint) makes it fully rigorous; see docs/04.
"""
from fractions import Fraction
import mpmath as mp
from .hankel import hankel_matrix
from .kernel import power_sums
from .taylor_zeta import power_sums_taylor


def enclosure(K, dps, taylor_radius=10, taylor_nodes=384, safety=100):
    """Return (p, eps): p = power sums at `dps`; eps_k = safety * max(route gap, precision gap)."""
    mp.mp.dps = dps
    p = power_sums(0, K)
    q = power_sums_taylor(K, taylor_radius, taylor_nodes)
    mp.mp.dps = int(dps * 1.5)
    p2 = power_sums(0, K)
    mp.mp.dps = dps
    eps = [None]
    for k in range(1, K + 1):
        gap = max(abs(p[k] - q[k]), abs(p[k] - p2[k]))
        eps.append(safety * max(gap, mp.mpf(10) ** (-dps + 5) * abs(p[k])))
    return p, eps


def _perturbation_norm(eps, r, shift):
    s = mp.mpf(0)
    for i in range(r + 1):
        for j in range(r + 1):
            s += eps[i + j + shift] ** 2
    return mp.sqrt(s)


def weyl_certificate(p, eps, r, shift=1):
    """Return dict with lambda_min, perturbation bound and verdict for H_r (shift 1) / K_r (shift 2)."""
    Hm = hankel_matrix(p, r, shift)
    lam = min(mp.eigsy(Hm, eigvals_only=True))
    # eigensolver rounding: conservatively 10^(10-dps) * ||H||_F, added to the input-enclosure term
    fro = mp.sqrt(sum(Hm[i, j] ** 2 for i in range(r + 1) for j in range(r + 1)))
    pert = _perturbation_norm(eps, r, shift) + mp.mpf(10) ** (10 - mp.mp.dps) * fro
    return {"r": r, "shift": shift, "lambda_min": lam, "perturbation": pert,
            "margin": lam - pert, "certified_pd": bool(lam - pert > 0)}


def exact_minors(p_rat, r, shift=1):
    """Leading principal minors of the rational Hankel matrix (Fractions), via fraction-exact Bareiss."""
    n = r + 1
    A = [[p_rat[i + j + shift] for j in range(n)] for i in range(n)]
    minors, prev = [], Fraction(1)
    M = [row[:] for row in A]
    for k in range(n - 1):
        if M[k][k] == 0:
            return minors  # degenerate; caller treats as failure
        for i in range(k + 1, n):
            for j in range(k + 1, n):
                M[i][j] = (M[i][j] * M[k][k] - M[i][k] * M[k][j]) / prev
        prev = M[k][k]
        minors.append(prev)
    minors.append(M[n - 1][n - 1])
    return minors


def to_rationals(p, digits=40):
    """Round each p_k to a rational with `digits` significant digits (exact Fraction)."""
    out = [None]
    for k in range(1, len(p)):
        out.append(Fraction(mp.nstr(p[k], digits, min_fixed=-10**9, max_fixed=10**9)))
    return out
