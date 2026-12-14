import os, sys, re
from fractions import Fraction
sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "src"))
import mpmath as mp
import rhh
from rhh import certificate, leangen, recovery, sweep


def test_exact_minors_match_float_det():
    mp.mp.dps = 50
    p = rhh.power_sums(0, 8)
    pr = certificate.to_rationals(p, 30)
    ms = certificate.exact_minors(pr, 3, 1)
    d = mp.det(rhh.hankel_matrix(p, 3, 1))
    assert abs(mp.mpf(ms[-1].numerator) / ms[-1].denominator - d) / d < 1e-15
    assert all(m > 0 for m in ms)


def test_weyl_certificate_positive_small_r():
    p, eps = certificate.enclosure(8, 80)
    for r in range(4):
        for sh in (1, 2):
            assert certificate.weyl_certificate(p, eps, r, sh)["certified_pd"]


def test_weyl_certificate_detects_failure():
    mp.mp.dps = 30
    p = [None, mp.mpf(1), mp.mpf("0.5"), mp.mpf(1), mp.mpf("1.125")]  # finite counterexample from the paper
    eps = [None] + [mp.mpf(0)] * 4
    assert not certificate.weyl_certificate(p, eps, 1, 2)["certified_pd"]  # det K_1 = -7/16


def test_lean_expression_matches_exact_minor():
    """The Lean text, evaluated with exact Fractions in Python, equals the exact minor (and is > 0)."""
    mp.mp.dps = 40
    p = rhh.power_sums(0, 8)
    pr = certificate.to_rationals(p, 30)
    for m in (1, 2, 3, 4):
        expr = leangen.minor_expr(pr, m, 1)
        py = re.sub(r"\((-?\d+)(?: / (\d+))? : ℚ\)", lambda g: "Fraction(%s,%s)" % (g.group(1), g.group(2) or 1), expr)
        val = eval(py, {"Fraction": Fraction})
        assert val == certificate.exact_minors(pr, m - 1, 1)[-1] and val > 0


def test_recovery_first_zero_digits_grow():
    mp.mp.dps = 80
    p = rhh.power_sums(0, 14)
    tab = recovery.recovery_table(p, 6, 2)
    assert tab[6][0] > tab[3][0] > tab[1][0] and tab[6][0] > 10


def test_precision_sweep_stable_low_order():
    res = sweep.lam_min_sweep(4, (40, 60))
    assert all(abs(res[40][r] - res[60][r]) / res[60][r] < 1e-15 for r in range(5))


def test_gauss_nodes_one_sided_monotone():
    """Falsifiable RH consequence (Prop. recovery): gamma^(r)_j >= gamma^(r+1)_j >= gamma_j."""
    mp.mp.dps = 100
    p = rhh.power_sums(0, 2 * 8 + 2)
    true = [mp.zetazero(n).imag for n in range(1, 5)]
    prev = None
    for r in range(3, 9):
        g = [1 / mp.sqrt(x) for x in rhh.gauss_nodes(p, r)[:4]]
        assert all(g[j] >= true[j] - mp.mpf(10) ** -60 for j in range(4))
        if prev:
            assert all(g[j] <= prev[j] + mp.mpf(10) ** -60 for j in range(4))
        prev = g
