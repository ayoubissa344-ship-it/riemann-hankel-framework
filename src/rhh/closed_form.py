"""Unconditional closed form of p_k via polygamma and derivatives of zeta'/zeta at 1/2."""
import mpmath as mp


def p_closed(k):
    f = lambda s: mp.zeta(s, derivative=1) / mp.zeta(s)
    d = mp.diff(f, mp.mpf(1) / 2, 2 * k - 1)
    L = (-2 * mp.factorial(2 * k - 1) * mp.mpf(4) ** k
         + mp.polygamma(2 * k - 1, mp.mpf(1) / 4) / mp.mpf(4) ** k + d)
    return (-1) ** (k + 1) * k * L / mp.factorial(2 * k)
