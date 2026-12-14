"""Independent route at s = 0: Taylor coefficients of Xi(z) = xi(1/2+z) via Cauchy integrals."""
import mpmath as mp


def Xi(z):
    s = mp.mpf(1) / 2 + z
    return mp.mpf(1) / 2 * s * (s - 1) * mp.pi ** (-s / 2) * mp.gamma(s / 2) * mp.zeta(s)


def power_sums_taylor(K, radius=10, nodes=384):
    R = mp.mpf(radius)
    vals = [Xi(R * mp.e ** (2j * mp.pi * k / nodes)) for k in range(nodes)]
    co = [sum(vals[k] * mp.e ** (-2j * mp.pi * k * n / nodes) for k in range(nodes)) / nodes / R ** n
          for n in range(2 * K + 1)]
    g = [(co[2 * n] / co[0]).real for n in range(K + 1)]
    p = [None]
    for k in range(1, K + 1):
        v = k * g[k] - sum((-1) ** (i + 1) * p[i] * g[k - i] for i in range(1, k))
        p.append(v * (-1) ** (k + 1))
    return p
