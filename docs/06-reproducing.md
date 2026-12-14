# Reproducing

    python -m venv .venv && . .venv/bin/activate
    pip install -r requirements.txt            # mpmath, sympy, numpy, matplotlib, pytest
    make test                                  # 18 tests, ~15 s
    make all                                   # every experiment + figures + tables (~3 min)
    make paper                                 # needs pdflatex; builds paper/main.pdf
    make verify                                # recomputes a subset and compares with results/*.json

| Command | Output | Time (laptop) |
|---|---|---|
| `python scripts/reproduce.py spectra` | `results/spectra_s0.json` | 2 s |
| `... sweep` | `precision_sweep.json` | 3 s |
| `... certify` | `certificates.json`, `lean/RHHankel/Certificate.lean` (r ≤ 24, 400 digits) | ≈ 4 min |
| `... recovery` | `recovery.json` (r ≤ 30, 400 digits) | 40 s |
| `... ratios` | `ratios.json` | 1 s |
| `... flow` | `flow_grid.json` (51 values of s) | 40 s |
| `... hierarchy`, `... closed` | `hierarchy.json`, `closed_form.json` | 15 s |
| `python scripts/make_figures.py` | `paper/figures/*.pdf/png` | 15 s |
| `python scripts/make_tables.py` | `docs/RESULTS.md` | 1 s |

`results/legacy/` holds the original threshold scans (r = 3..10, bisection at 80–170 digits); they are kept
as shipped with the paper and are used by Fig. 6.

Docker: `docker build -t rhh . && docker run --rm rhh`.
Determinism: no random numbers; all outputs depend only on mpmath version and precision. `results/SHA256SUMS` lists checksums of the shipped JSON.
Zenodo DOI: set once with `python scripts/set_doi.py 10.5281/zenodo.NNNNNNN` (updates README, CITATION.cff, paper).
