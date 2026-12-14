#!/usr/bin/env python3
"""Render docs/RESULTS.md (tables) from results/*.json.  python scripts/make_tables.py"""
import json, os
ROOT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..")
R = lambda n: json.load(open(os.path.join(ROOT, "results", n + ".json")))
L = ["# Results (auto-generated from `results/*.json` by `scripts/make_tables.py`)", "",
     "All numbers: mpmath floating point. See `docs/04-certificates.md` for what is and is not rigorous.", ""]
d = R("spectra_s0")
L += ["## 1. Hankel spectra at s = 0 (%d digits)" % d["dps"], "", "| r | λ_min(H_r) | λ_min(K_r) | log10 cond(H_r) |", "|---|---|---|---|"]
for r in range(d["rmax"] + 1):
    L.append("| %d | %s | %s | %s |" % (r, d["lmin_H"][r], d["lmin_K"][r], d["log10_cond_H"][r]))
c = R("certificates")
L += ["", "## 2. Conditional certificates (dps = %d)" % c["dps"], "",
      "Enclosure `|p_k - p~_k| <= eps_k` with relative eps up to %s; `margin = λ_min − Weyl perturbation`." % max(c["eps_rel"], key=float), "",
      "| matrix | r | λ_min | perturbation | margin | certified PD |", "|---|---|---|---|---|---|"]
for x in c["rows"]:
    L.append("| %s | %d | %s | %s | %s | %s |" % (x["matrix"], x["r"], x["lambda_min"], x["perturbation"], x["margin"], "yes" if x["certified_pd"] else "NO"))
L += ["", "All certified: **%s** (r ≤ %d, i.e. power sums p_1..p_%d)." % (c["all_certified"], c["rmax"], 2 * c["rmax"] + 2), ""]
s = R("precision_sweep")
L += ["## 3. Precision sweep: relative deviation of λ_min(H_r) from the %d-digit value" % s["dps_list"][-1], "",
      "| r | " + " | ".join("%s digits" % k for k in s["dps_list"][:-1]) + " |", "|---|" + "---|" * (len(s["dps_list"]) - 1)]
for x in s["rows"]:
    L.append("| %d | " % x["r"] + " | ".join(x["rel_dev_vs_top"][str(k)] for k in s["dps_list"][:-1]) + " |")
r = R("recovery")
L += ["", "## 4. Gauss-node recovery: correct digits of γ_n (rows r, columns n = 1..%d; %d-digit arithmetic)" % (r["nzeros"], r["dps"]), "",
      "| r | " + " | ".join("n=%d" % (n + 1) for n in range(r["nzeros"])) + " |", "|---|" + "---|" * r["nzeros"]]
for i, row in enumerate(r["digits"]):
    L.append("| %d | " % i + " | ".join("–" if v is None else "%.1f" % v for v in row) + " |")
L += ["", "Digits gained per order (least squares): " + ", ".join("γ_%s: %.2f" % (k, v) for k, v in r["gain_per_order"].items() if v), ""]
h = R("hierarchy")
L += ["## 5. Moment hierarchy (finite differences vs closed form)", "", "| k | finite diff | RHS | rel. err |", "|---|---|---|---|"]
for x in h["rows"]:
    L.append("| %d | %s | %s | %s |" % (x["k"], x["finite_diff"], x["rhs"], x["rel_err"]))
t = R("legacy/thresholds_extended")
L += ["", "## 6. Hankel thresholds s_r (sign change of λ_min(H_r(s)); floating point)", "", "| r | s_lo | s_hi |", "|---|---|---|"]
for x in t["rows"]:
    L.append("| %d | %s | %s |" % (x["r"], x["s_lo"], x["s_hi"]))
open(os.path.join(ROOT, "docs", "RESULTS.md"), "w").write("\n".join(L) + "\n")
print("wrote docs/RESULTS.md")
