#!/usr/bin/env python3
"""Reproducibility script for the unified Riemann moment-Hankel paper.

Computes the power sums p_k = sum_n a_n^k, a_n = -1/z_n^2, of the centered
completed zeta function from Taylor coefficients of Xi(z) = xi(1/2+z), using
two independent Cauchy-integral discretizations (different radius R and
number of nodes M), and reports
  * the agreement between the two computations,
  * the closed-form check for small k (polygamma / (zeta'/zeta) derivatives),
  * the smallest eigenvalues of the Hankel matrices H_r, K_r.

This is HIGH-PRECISION FLOATING-POINT evidence, not an interval-arithmetic
certificate.  A rigorous certificate would replace mpmath by Arb/ball arithmetic.
"""
import sys
import mpmath as mp

DPS = int(sys.argv[1]) if len(sys.argv) > 1 else 300
RMAX = int(sys.argv[2]) if len(sys.argv) > 2 else 8
mp.mp.dps = DPS

def Xi(z):
    s = mp.mpf(1) / 2 + z
    return mp.mpf(1) / 2 * s * (s - 1) * mp.pi ** (-s / 2) * mp.gamma(s / 2) * mp.zeta(s)

def power_sums(R, M, K):
    R = mp.mpf(R)
    vals = [Xi(R * mp.e ** (2j * mp.pi * k / M)) for k in range(M)]
    co = [sum(vals[k] * mp.e ** (-2j * mp.pi * k * n / M) for k in range(M)) / M / R ** n
          for n in range(2 * K + 1)]
    g = [(co[2 * n] / co[0]).real for n in range(K + 1)]
    p = [None]
    for k in range(1, K + 1):
        s = k * g[k] - sum((-1) ** (i + 1) * p[i] * g[k - i] for i in range(1, k))
        p.append(s * (-1) ** (k + 1))
    return p

def closed_form(k):
    f = lambda s: mp.zeta(s, derivative=1) / mp.zeta(s)
    d = mp.diff(f, mp.mpf(1) / 2, 2 * k - 1)
    L = (-2 * mp.factorial(2 * k - 1) * mp.mpf(4) ** k
         + mp.polygamma(2 * k - 1, mp.mpf(1) / 4) / mp.mpf(4) ** k + d)
    return (-1) ** (k + 1) * k * L / mp.factorial(2 * k)

K = 2 * RMAX + 2
pA = power_sums(10, 384, K)
pB = power_sums(8, 512, K)
worst = max(abs(pA[k] - pB[k]) / abs(pA[k]) for k in range(1, K + 1))
print(f"dps={DPS}  max relative disagreement between two runs, k<=%d: %s" % (K, mp.nstr(worst, 3)))
for k in (1, 2, 3):
    pc = closed_form(k)
    print(f"closed form k={k}: rel.err vs Taylor = {mp.nstr(abs(pc - pA[k]) / pA[k], 3)}")
print("p_1..p_4 =", [mp.nstr(pA[k], 15) for k in range(1, 5)])
print("p_{k+1}/p_k =", [mp.nstr(pA[k + 1] / pA[k], 8) for k in range(1, 10)],
      " a_1 = 1/14.134725141734693^2 =", mp.nstr(1 / mp.mpf("14.134725141734693") ** 2, 8))
print(" r   lambda_min(H_r)    lambda_min(K_r)    min leading minor sign")
for r in range(0, RMAX + 1):
    H = mp.matrix(r + 1, r + 1); Kk = mp.matrix(r + 1, r + 1)
    for i in range(r + 1):
        for j in range(r + 1):
            H[i, j] = pA[i + j + 1]; Kk[i, j] = pA[i + j + 2]
    eh = mp.eigsy(H, eigvals_only=True); ek = mp.eigsy(Kk, eigvals_only=True)
    print(f"{r:2d}  {mp.nstr(min(eh), 6):>16}  {mp.nstr(min(ek), 6):>16}   {'+' if min(eh) > 0 and min(ek) > 0 else '-'}")
