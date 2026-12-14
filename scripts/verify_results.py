#!/usr/bin/env python3
"""Recompute a fast subset and compare with the shipped results; check checksums.  python scripts/verify_results.py"""
import hashlib, json, os, sys
ROOT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..")
sys.path.insert(0, os.path.join(ROOT, "src")); sys.path.insert(0, os.path.join(ROOT, "tests"))
import mpmath as mp
import rhh
from rhh import certificate
ok = True
def check(name, cond):
    global ok; ok &= bool(cond); print(("PASS " if cond else "FAIL ") + name)
# 1. checksums of shipped results (informational if files were regenerated)
sums = os.path.join(ROOT, "results", "SHA256SUMS")
bad = []
for line in open(sums):
    h, f = line.split(); p = os.path.join(ROOT, "results", f)
    if hashlib.sha256(open(p, "rb").read()).hexdigest() != h: bad.append(f)
print("checksums: %s" % ("all match" if not bad else "differ (regenerated?): " + ", ".join(bad)))
# 2. fresh recomputation of certificates up to r=6 vs stored verdicts
mp.mp.dps = 120
p, eps = certificate.enclosure(14, 120)
stored = json.load(open(os.path.join(ROOT, "results", "certificates.json")))
for x in stored["rows"]:
    if x["r"] <= 6:
        c = certificate.weyl_certificate(p, eps, x["r"], 1 if x["matrix"] == "H" else 2)
        check("cert %s_%d matches stored verdict and lambda_min" % (x["matrix"], x["r"]),
              c["certified_pd"] == x["certified_pd"] and abs(c["lambda_min"] / mp.mpf(x["lambda_min"]) - 1) < 1e-6)
# 3. recovery digits r=6
from rhh import recovery
mp.mp.dps = 120
tab = recovery.recovery_table(rhh.power_sums(0, 14), 6, 2)
st = json.load(open(os.path.join(ROOT, "results", "recovery.json")))["digits"]
check("recovery digits (gamma_1, r=6) match stored", abs(tab[6][0] - st[6][0]) < 0.05)
sys.exit(0 if ok else 1)
