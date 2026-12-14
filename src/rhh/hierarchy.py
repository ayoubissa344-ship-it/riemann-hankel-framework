"""Closed moment hierarchy dp_k/ds = -(4k^2+2k) p_{k+1} + 4k sum_{i=1}^k p_i p_{k+1-i}."""
import mpmath as mp
from .kernel import power_sums


def hierarchy_rhs(p, k):
    S = sum(p[i] * p[k + 1 - i] for i in range(1, k + 1))
    return -(4 * k * k + 2 * k) * p[k + 1] + 4 * k * S


def check_hierarchy_fd(s=0, h="0.001", K=6, kmax=4):
    h = mp.mpf(h)
    pp = power_sums(s + h, K); pm = power_sums(s - h, K); p0 = power_sums(s, K)
    out = []
    for k in range(1, kmax + 1):
        fd = (pp[k] - pm[k]) / (2 * h)
        rhs = hierarchy_rhs(p0, k)
        out.append({"k": k, "finite_diff": mp.nstr(fd, 12), "rhs": mp.nstr(rhs, 12),
                    "rel_err": mp.nstr(abs(fd - rhs) / abs(rhs), 3)})
    return out
