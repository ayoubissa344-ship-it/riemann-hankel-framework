"""Stored JSON in results/ must agree with a fresh recomputation (guards against stale results)."""
import json, os, sys
sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "src"))
import mpmath as mp
import rhh
RES = os.path.join(os.path.dirname(__file__), "..", "results")


def test_stored_spectra_match_fresh():
    d = json.load(open(os.path.join(RES, "spectra_s0.json")))
    mp.mp.dps = 120
    p = rhh.power_sums(0, 2 * 5 + 2)
    for r in range(6):
        assert abs(rhh.min_eig(p, r, 1) / mp.mpf(d["lmin_H"][r]) - 1) < 1e-6
        assert abs(rhh.min_eig(p, r, 2) / mp.mpf(d["lmin_K"][r]) - 1) < 1e-6


def test_all_stored_certificates_positive():
    d = json.load(open(os.path.join(RES, "certificates.json")))
    assert d["all_certified"] and d["rmax"] >= 16
