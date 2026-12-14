#!/usr/bin/env python3
"""Hankel spectra along the de Bruijn--Newman deformation (Titchmarsh scaling).

Xi_s(z) = 2 * int_0^inf e^{s u^2} Phi(u) cosh(z u) du,
Phi(u) = sum_{n>=1} (2 pi^2 n^4 e^{9u/2} - 3 pi n^2 e^{5u/2}) exp(-pi n^2 e^{2u}).
s = 0 is the centered completed zeta function Xi(z) = xi(1/2+z).
(In Rodgers--Tao scaling t = 4 s.)  Floating-point (mpmath), not interval arithmetic.
Usage: python3 hankel_flow.py DPS RMAX s1 s2 ...
"""
import sys
import mpmath as mp

DPS = int(sys.argv[1]); RMAX = int(sys.argv[2]); S = [mp.mpf(x) for x in sys.argv[3:]]
mp.mp.dps = DPS
NT = 16  # terms of the theta sum (pi*NT^2 >> DPS*ln10 at u>=0 is not needed beyond this)

def Phi(u):
    e2 = mp.e ** (2 * u); a = mp.e ** (mp.mpf(9) / 2 * u); b = mp.e ** (mp.mpf(5) / 2 * u)
    tot = mp.mpf(0)
    for n in range(1, NT + 1):
        tot += (2 * mp.pi ** 2 * n ** 4 * a - 3 * mp.pi * n ** 2 * b) * mp.e ** (-mp.pi * n ** 2 * e2)
    return tot

def power_sums(s, K):
    pts = [0, mp.mpf(1) / 2, 1, mp.mpf(3) / 2, 2, 3, 4]
    def M(n):
        return mp.quad(lambda u: mp.e ** (s * u * u) * Phi(u) * u ** (2 * n), pts)
    Ms = [M(n) for n in range(K + 1)]
    g = [Ms[n] / (mp.factorial(2 * n) * Ms[0]) for n in range(K + 1)]
    p = [None]
    for k in range(1, K + 1):
        v = k * g[k] - sum((-1) ** (i + 1) * p[i] * g[k - i] for i in range(1, k))
        p.append(v * (-1) ** (k + 1))
    return p

K = 2 * RMAX + 2
for s in S:
    p = power_sums(s, K)
    print(f"s = {mp.nstr(s, 6)}   p1 = {mp.nstr(p[1], 12)}   p2 = {mp.nstr(p[2], 8)}")
    first_bad = None
    row = []
    for r in range(RMAX + 1):
        H = mp.matrix(r + 1, r + 1)
        for i in range(r + 1):
            for j in range(r + 1):
                H[i, j] = p[i + j + 1]
        lam = min(mp.eigsy(H, eigvals_only=True))
        row.append(lam)
        if lam <= 0 and first_bad is None:
            first_bad = r
    print("  lambda_min(H_r), r=0..%d:" % RMAX, [mp.nstr(x, 4) for x in row])
    print("  first r with lambda_min <= 0:", first_bad)
