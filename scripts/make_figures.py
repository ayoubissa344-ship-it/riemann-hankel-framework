#!/usr/bin/env python3
"""Draw all paper figures from results/*.json (no recomputation).  python scripts/make_figures.py"""
import json, os, math
import numpy as np
import mpmath as mp
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.ticker
from matplotlib.colors import SymLogNorm

ROOT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..")
R = lambda n: json.load(open(os.path.join(ROOT, "results", n + ".json")))
OUT = os.path.join(ROOT, "paper", "figures")
os.makedirs(OUT, exist_ok=True)
plt.rcParams.update({"font.size": 9, "axes.grid": True, "grid.alpha": .25, "axes.spines.top": False,
                     "axes.spines.right": False, "figure.dpi": 150, "savefig.bbox": "tight", "font.family": "serif",
                     "mathtext.fontset": "cm"})
C = {"H": "#1f4e9c", "K": "#c4472d", "g": "#2a8f5a", "k": "#333333"}


def save(fig, name):
    fig.savefig(os.path.join(OUT, name + ".pdf")); fig.savefig(os.path.join(OUT, name + ".png"), dpi=200); plt.close(fig)
    print("figure", name)


def fnum(x):
    return float(x)


def fig_spectra():
    d = R("spectra_s0"); r = np.arange(d["rmax"] + 1)
    fig, ax = plt.subplots(1, 2, figsize=(7.2, 2.8))
    ax[0].semilogy(r, [fnum(x) for x in d["lmin_H"]], "o-", c=C["H"], label=r"$\lambda_{\min}(H_r)$")
    ax[0].semilogy(r, [fnum(x) for x in d["lmin_K"]], "s-", c=C["K"], label=r"$\lambda_{\min}(K_r)$")
    ax[0].set_xlabel("order $r$"); ax[0].set_ylabel("smallest eigenvalue"); ax[0].legend(frameon=False)
    ax[0].set_title("Hankel spectra at $s=0$ (all positive)")
    ax[1].plot(r, [fnum(x) for x in d["log10_cond_H"]], "o-", c=C["H"], label="$H_r$")
    ax[1].plot(r, [fnum(x) for x in d["log10_cond_K"]], "s-", c=C["K"], label="$K_r$")
    z = np.polyfit(r[2:], [fnum(x) for x in d["log10_cond_H"]][2:], 1)
    ax[1].set_xlabel("order $r$"); ax[1].set_ylabel(r"$\log_{10}\,\kappa_2$"); ax[1].legend(frameon=False)
    ax[1].set_title(r"conditioning: $\approx %.1f$ digits lost per order" % z[0])
    fig.tight_layout(); save(fig, "fig1_spectra")


def fig_sweep():
    d = R("precision_sweep"); r = [x["r"] for x in d["rows"]]
    fig, ax = plt.subplots(figsize=(3.6, 2.8))
    for dps, m in zip(d["dps_list"][:-1], ("o", "s")):
        ax.semilogy(r, [max(fnum(x["rel_dev_vs_top"][str(dps)]), 1e-130) for x in d["rows"]], m + "-", label="%d digits" % dps)
    ax.axhline(1, c="k", ls=":", lw=.8)
    ax.set_xlabel("order $r$"); ax.set_ylabel(r"rel. deviation of $\lambda_{\min}(H_r)$")
    ax.set_title("precision needed grows $\\approx 7$ digits / order", fontsize=8.5); ax.legend(frameon=False)
    fig.tight_layout(); save(fig, "fig2_precision")


def fig_cert():
    d = R("certificates"); fig, ax = plt.subplots(figsize=(3.8, 2.9))
    for nm, m in (("H", "o"), ("K", "s")):
        rows = [x for x in d["rows"] if x["matrix"] == nm]
        ax.plot([x["r"] for x in rows], [float(mp.log10(mp.mpf(x["lambda_min"]))) for x in rows], m + "-", c=C[nm], label=r"$\log_{10}\lambda_{\min}(%s_r)$" % nm)
    rows = [x for x in d["rows"] if x["matrix"] == "H"]
    ax.plot([x["r"] for x in rows], [float(mp.log10(mp.mpf(x["perturbation"]))) for x in rows], "--", c=C["k"], label=r"$\log_{10}$ Weyl perturbation")
    ax.set_xlabel("order $r$"); ax.set_ylabel("$\\log_{10}$"); ax.legend(frameon=False, fontsize=7.5)
    ax.set_title("Conditional certificates: $H_r,K_r\\succ0$, $r\\leq %d$" % d["rmax"], fontsize=8.5)
    fig.tight_layout(); save(fig, "fig3_certificates")


def fig_recovery():
    d = R("recovery"); T = d["digits"]; n = d["nzeros"]
    A = np.full((len(T), n), np.nan)
    for i, row in enumerate(T):
        for j, v in enumerate(row):
            if v is not None: A[i, j] = max(v, 0)
    fig, ax = plt.subplots(1, 2, figsize=(7.4, 3.0), gridspec_kw={"width_ratios": [1.15, 1]})
    im = ax[0].imshow(A.T, origin="lower", aspect="auto", cmap="viridis", extent=[-.5, len(T) - .5, .5, n + .5])
    ax[0].xaxis.set_major_locator(matplotlib.ticker.MaxNLocator(integer=True)); ax[0].yaxis.set_major_locator(matplotlib.ticker.MaxNLocator(integer=True))
    ax[0].grid(False); ax[0].set_xlabel("Gauss order $r$ ($r{+}1$ nodes, $2r{+}2$ power sums)"); ax[0].set_ylabel("zero index $n$")
    cb = fig.colorbar(im, ax=ax[0], pad=.02); cb.set_label("correct digits of $\\gamma_n$")
    r = np.arange(len(T)); y = [row[0] for row in T]
    ax[1].plot(r, y, "o", c=C["H"]); sl, ic = np.polyfit(r[-8:], y[-8:], 1)
    ax[1].plot(r[-8:], sl * r[-8:] + ic, "-", c=C["K"], lw=1.4, label="slope $%.2f$ digits/order (last 8 orders)" % sl)
    ax[1].set_xlabel("order $r$"); ax[1].set_ylabel("correct digits of $\\gamma_1$"); ax[1].legend(frameon=False)
    ax[1].set_title("first zero from Taylor data of $\\Xi$ at $0$", fontsize=8.5)
    fig.tight_layout(); save(fig, "fig4_recovery")


def fig_ratios():
    d = R("ratios"); k = [x["k"] for x in d["rows"]]; e = [fnum(x["rel_err"]) for x in d["rows"]]
    fig, ax = plt.subplots(figsize=(3.8, 2.9)); ax.semilogy(k, e, "o", c=C["H"], ms=3.5, label=r"$|p_{k+1}/p_k-a_1|/a_1$")
    rho = fnum(d["a2_over_a1"]); k0 = k[8]; e0 = e[8]
    ax.semilogy(k, [e0 * rho ** (kk - k0) for kk in k], "-", c=C["K"], lw=1, label=r"$(a_2/a_1)^k$, $a_2/a_1=%.4f$" % rho)
    ax.set_xlabel("$k$"); ax.legend(frameon=False, fontsize=7.5); ax.set_title("ratio limit and its geometric rate", fontsize=8.5)
    fig.tight_layout(); save(fig, "fig5_ratios")


def fig_flow():
    g = R("flow_grid"); s = np.array(g["s"]); L = np.array(g["lmin_H"]); th = R("legacy/thresholds_extended")["rows"]
    fig, ax = plt.subplots(1, 2, figsize=(7.4, 3.0), gridspec_kw={"width_ratios": [1.25, 1]})
    im = ax[0].pcolormesh(s, np.arange(L.shape[1]), L.T, cmap="RdBu", shading="nearest",
                          norm=SymLogNorm(linthresh=1e-30, vmin=-1e2, vmax=1e2))
    ax[0].grid(False); ax[0].set_xlabel("heat parameter $s$"); ax[0].set_ylabel("order $r$")
    cb = fig.colorbar(im, ax=ax[0], pad=.02); cb.set_label(r"$\lambda_{\min}(H_r(s))$ (symlog)")
    ax[0].set_title("red: positive, blue: negative", fontsize=8.5)
    rr = [x["r"] for x in th]; sr = [fnum(x["s_lo"]) for x in th]
    ax[1].plot(rr, sr, "o-", c=C["K"]); ax[1].axhline(0, c="k", lw=.7, ls=":")
    ax[1].set_xlabel("order $r$"); ax[1].set_ylabel("threshold $s_r$ (sign change)")
    ax[1].set_title("monotone thresholds, $s_{10}\\approx%.3f$" % sr[-1], fontsize=8.5)
    fig.tight_layout(); save(fig, "fig6_flow_thresholds")


def fig_minors():
    d = R("certificates")["exact_minors"]; fig, ax = plt.subplots(figsize=(3.6, 2.8))
    for key, m, c in (("H_3", "o", C["H"]), ("K_3", "s", C["K"])):
        v = [fnum(x) for x in d[key]["log10_minors"]]; ax.plot(range(1, len(v) + 1), v, m + "-", c=c, label="leading minors of $%s_3$" % key[0])
    ax.set_xlabel("minor size $m$"); ax.set_ylabel("$\\log_{10}\\Delta_m$ (exact rational)"); ax.legend(frameon=False, fontsize=7.5)
    ax.set_title("minors verified in Lean by \\texttt{norm\\_num}".replace("\\texttt{", "").replace("}", "").replace("\\_", "_"), fontsize=8.5)
    fig.tight_layout(); save(fig, "fig7_minors")


if __name__ == "__main__":
    for f in (fig_spectra, fig_sweep, fig_cert, fig_recovery, fig_ratios, fig_flow, fig_minors):
        f()
