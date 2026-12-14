# Certificates: what is rigorous and what is not

## The chain
1. **Enclosure (empirical).** `rhh.certificate.enclosure` computes pₖ at precision d, by Route B, and at 1.5 d.
   εₖ = 100 · max(|route gap|, |precision gap|, 10^(5−d)|pₖ|).
2. **Weyl (exact).** For symmetric A, E: λ_min(A+E) ≥ λ_min(A) − ‖E‖₂ ≥ λ_min(A) − ‖E‖_F, with E = (ε_{i+j+s}).
   An extra term 10^(10−d)‖H̃‖_F covers eigensolver rounding.
3. **Verdict.** margin = λ_min(H̃) − perturbation > 0 ⇒ H ≻ 0 *given step 1*.

Output (`results/certificates.json`, d = 400): **Hᵣ ≻ 0 and Kᵣ ≻ 0 for all 0 ≤ r ≤ 24** (p₁..p₅₀). Step 1 is the only
non-rigorous input; its relative size is ≈ 10⁻³⁸¹ (the Gauss–Legendre degree is chosen from the working precision, see `rhh.kernel._auto_degree`), against λ_min(H₂₄) ≈ 10⁻¹⁷⁹.

## Exact rational minors (`exact_minors`, Lean file)
pₖ rounded to 40 significant digits become rationals; leading principal minors of H̃₃, K̃₃ (Bareiss, `Fraction`) are all positive.
`leangen.emit` writes the same 24-term Leibniz expansions as Lean `norm_num` goals; `tests/test_certificate.py` evaluates the *Lean text itself*
with exact fractions and compares to the Bareiss minors.

## Making it fully rigorous
Replace Route A/B by Arb ball arithmetic (python-flint): `acb.zeta`, `acb.gamma`, certified Cauchy integral with tail bound
for the Taylor route. Then step 1 becomes a theorem, and so does the proposition "Hᵣ, Kᵣ ≻ 0 for r ≤ 16". `python-flint` was not
installable in the build environment (no network), so this remains the first open engineering item.

## What a certificate can never do
It cannot prove RH: the criterion needs all r. It can only *refute* the criterion (a certified negative eigenvalue) or add finite evidence.
Rodgers–Tao (Λ ≥ 0) shows that for s < 0 negative directions *exist*, but they appear only at large r, far beyond low-order tests.
