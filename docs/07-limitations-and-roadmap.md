# Limitations and roadmap

## Limitations (read before citing)
1. The repository does **not** prove RH and does not claim to. All positivity statements for finitely many r are evidence only.
2. Certificates are conditional on an empirical enclosure (see 04).
3. Thresholds sᵣ ≈ −0.99 are far below the proven bound Λ ≥ 0 (Rodgers–Tao): they are consistent with it and add nothing to it.
4. Gauss-node recovery of zeros is a *consequence* of RH being used as input to an interpolation, not a new way to find zeros
   (zeros are already known to enormous height).

## Highest-value next steps (in order)
1. **Arb ball arithmetic** for Route A/B → unconditional "Hᵣ, Kᵣ ≻ 0, r ≤ R" theorem; push R by raising precision (≈ 8 digits per order).
2. Extend the Lean files: formalize the finite counterexample and the Vandermonde expansion.
3. **Search for a refutation**: a certified negative eigenvalue of Hᵣ(0) at some r would disprove RH; scan r ≫ 16 at ≥ 8r+30 digits with Arb.
4. **Sharper analytic input**: positivity of the Hankel determinants is a statement about Gaussian-type quadrature of the theta
   measure; asymptotics of det Hᵣ as r → ∞ (Szegő-type) is the natural place for a genuine theorem.
5. **Formalize Hamburger/Stieltjes** in Mathlib (independent value for the community).
