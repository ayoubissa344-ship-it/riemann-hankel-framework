"""Precision sweeps and conditioning diagnostics for Hankel spectra."""
import mpmath as mp
from .kernel import power_sums
from .hankel import hankel_matrix


def lam_min_sweep(rmax, dps_list, s=0, shift=1):
    """lambda_min(H_r) for r = 0..rmax at several working precisions -> dict dps -> [lam_r]."""
    out = {}
    for dps in dps_list:
        mp.mp.dps = dps
        p = power_sums(s, 2 * rmax + 2)
        out[dps] = [min(mp.eigsy(hankel_matrix(p, r, shift), eigvals_only=True)) for r in range(rmax + 1)]
    return out


def condition_numbers(p, rmax, shift=1):
    res = []
    for r in range(rmax + 1):
        ev = mp.eigsy(hankel_matrix(p, r, shift), eigvals_only=True)
        res.append(max(ev) / min(ev) if min(ev) > 0 else mp.inf)
    return res


def digits_needed(p, r, shift=1):
    """Heuristic: decimal digits lost = log10(cond); working precision should exceed it by a margin."""
    ev = mp.eigsy(hankel_matrix(p, r, shift), eigvals_only=True)
    return mp.log10(max(ev) / min(ev))
