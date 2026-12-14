import os, sys
sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "src"))
import mpmath as mp
import sympy as sp
import rhh

mp.mp.dps = 40


def test_p1_known_constant():
    p = rhh.power_sums(0, 4)
    assert abs(p[1] - mp.mpf("0.0231049931154189707889338")) < mp.mpf("1e-22")


def test_moments_match_quad():
    f = lambda u: mp.e ** (0.3 * u * u) * rhh.phi(u) * u ** 4
    ref = mp.quad(f, [0, 0.5, 1, 2, 3, 5])
    M = rhh.moments(0.3, 3)
    assert abs(M[2] - ref) / abs(ref) < mp.mpf("1e-25")


def test_closed_form_vs_moments():
    p = rhh.power_sums(0, 4)
    for k in (1, 2):
        assert abs(rhh.p_closed(k) - p[k]) / p[k] < mp.mpf("1e-20")


def test_hankel_psd_s0_small_r():
    p = rhh.power_sums(0, 8)
    for r in range(4):
        assert rhh.min_eig(p, r, 1) > 0 and rhh.min_eig(p, r, 2) > 0


def test_hierarchy_symbolic():
    v = sp.symbols("v"); K = 7
    c = sp.symbols("c0:%d" % (K + 2))
    P = sum(c[k] * v ** k for k in range(K + 2))
    rhs = sp.expand(4 * P ** 2 - 6 * sp.diff(P, v) - 4 * v * sp.diff(P, v, 2) + 8 * v * P * sp.diff(P, v))
    for k in range(K):
        lhs = -(4 * (k + 1) ** 2 + 2 * (k + 1)) * c[k + 1] + 4 * (k + 1) * sum(c[j] * c[k - j] for j in range(k + 1))
        assert sp.simplify(rhs.coeff(v, k) - lhs) == 0


def test_hierarchy_numeric():
    rows = rhh.check_hierarchy_fd(0, "0.002", 4, 2)
    assert all(mp.mpf(r["rel_err"]) < 1e-4 for r in rows)


def test_counterexample_dets():
    a = [mp.mpf(1), 0.5j, -0.5j]
    p = [None] + [sum(x ** k for x in a) for k in range(1, 5)]
    assert abs((p[1] * p[3] - p[2] ** 2) - mp.mpf(3) / 4) < 1e-30
    assert abs((p[2] * p[4] - p[3] ** 2) + mp.mpf(7) / 16) < 1e-30


def test_finite_family_psd():
    import random
    random.seed(1)
    a = [mp.mpf(random.random()) for _ in range(6)]
    p = [None] + [sum(x ** k for x in a) for k in range(1, 12)]
    for r in range(4):
        assert rhh.min_eig(p, r, 1) >= -mp.mpf("1e-30")


def test_gauss_node_bound():
    p = rhh.power_sums(0, 8)
    nodes = rhh.gauss_nodes(p, 3)
    for n, x in enumerate(nodes, start=1):
        assert 1 / mp.sqrt(x) >= mp.zetazero(n).imag - mp.mpf("1e-20")
