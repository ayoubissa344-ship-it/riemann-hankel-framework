"""Riemann kernel, heat-flow moments and power sums of the parameters a_n(s) = -1/z_n^2.

Xi_s(z) = 2 * int_0^inf e^{s u^2} Phi(u) cosh(z u) du  (Titchmarsh scaling; Rodgers-Tao t = 4 s).
"""
import mpmath as mp

# Subinterval boundaries; the fine mesh near 0 resolves e^{s u^2} for strongly negative s.
BOUNDS = [0, 0.02, 0.05, 0.1, 0.2, 0.35, 0.5, 0.75, 1, 1.5, 2, 3, 4, 5]


def _nterms(dps):
    return int(mp.sqrt(dps * 2.31 / mp.pi)) + 3


def phi(u, nterms=None):
    """Phi(u) = sum_n (2 pi^2 n^4 e^{9u/2} - 3 pi n^2 e^{5u/2}) exp(-pi n^2 e^{2u})."""
    if nterms is None:
        nterms = _nterms(mp.mp.dps)
    e2 = mp.e ** (2 * u)
    a = mp.e ** (mp.mpf(9) / 2 * u)
    b = mp.e ** (mp.mpf(5) / 2 * u)
    tot = mp.mpf(0)
    for n in range(1, nterms + 1):
        tot += (2 * mp.pi ** 2 * n ** 4 * a - 3 * mp.pi * n ** 2 * b) * mp.e ** (-mp.pi * n ** 2 * e2)
    return tot


def _nodes(degree):
    gl = mp.calculus.quadrature.GaussLegendre(mp.mp)
    return gl.calc_nodes(degree, mp.mp.prec)


def _auto_degree(dps):
    """Gauss-Legendre degree needed per subinterval; 6 limits agreement to ~1e-114, 7 reaches ~1e-190."""
    return 6 if dps <= 110 else 7 if dps <= 220 else 8 if dps <= 420 else 9


def moments(s, K, degree=None):
    """M_n(s) = int_0^inf e^{s u^2} Phi(u) u^{2n} du for n = 0..K (one shared quadrature)."""
    s = mp.mpf(s)
    degree = degree or _auto_degree(mp.mp.dps)
    nodes = _nodes(degree)
    nt = _nterms(mp.mp.dps)
    M = [mp.mpf(0)] * (K + 1)
    for lo, hi in zip(BOUNDS[:-1], BOUNDS[1:]):
        lo = mp.mpf(lo); hi = mp.mpf(hi)
        half = (hi - lo) / 2; mid = (hi + lo) / 2
        for x, w in nodes:
            u = mid + half * x
            f = w * half * mp.e ** (s * u * u) * phi(u, nt)
            u2 = u * u
            pw = mp.mpf(1)
            for n in range(K + 1):
                M[n] += f * pw
                pw *= u2
    return M


def power_sums_from_moments(M):
    """Newton: p_k = sum a_n^k from gamma_n = M_n / ((2n)! M_0); returns [None, p_1, ..., p_K]."""
    K = len(M) - 1
    g = [M[n] / (mp.factorial(2 * n) * M[0]) for n in range(K + 1)]
    p = [None]
    for k in range(1, K + 1):
        v = k * g[k] - sum((-1) ** (i + 1) * p[i] * g[k - i] for i in range(1, k))
        p.append(v * (-1) ** (k + 1))
    return p


def power_sums(s, K, degree=None):
    return power_sums_from_moments(moments(s, K, degree))
