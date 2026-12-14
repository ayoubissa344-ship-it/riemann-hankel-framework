# Numerical methods

## Route A — theta-kernel moments (`rhh.kernel`)
Mₙ(s) = ∫₀^∞ e^{su²} Φ(u) u^{2n} du, γₙ = Mₙ / ((2n)! M₀), then Newton → pₖ.
Quadrature: composite Gauss–Legendre (degree 6/7/8/9 chosen from the working precision; 13 subintervals with a fine mesh near 0 so that e^{su²} is resolved for very
negative s); one shared set of nodes evaluates all moments. Φ is summed over `⌈√(dps·2.31/π)⌉+3` theta terms.

## Route B — Taylor coefficients (`rhh.taylor_zeta`, s = 0 only)
Cauchy integral on |z| = R (R = 10, 384 nodes) of Ξ(z) = ½ s(s−1) π^(−s/2) Γ(s/2) ζ(s), s = ½ + z.
Independent of Route A (uses mpmath ζ, Γ instead of theta quadrature).

## Route C — closed form (`rhh.closed_form`)
pₖ via polygamma(2k−1, ¼) and (2k−1)-th derivative of ζ′/ζ at ½ (checked for k ≤ 3).

Agreement A vs B: ≈ 10⁻⁹² at 100 digits, ≈ 10⁻¹⁹¹ at 200 digits, ≈ 10⁻³⁸¹ at 400 digits (degree adapted to precision).

## Precision rule
κ₂(Hᵣ) ≈ 10^(6.7 r): about **7 digits lost per order**. Use `dps ≳ 8r + 30` for sign statements;
`precision_sweep.json` shows r = 10 is garbage at 60 digits and stable to 35 digits at 100.

## Gauss nodes (`rhh.hankel.gauss_nodes`)
Cholesky H = LLᵀ; nodes = eig(L⁻¹ K L⁻ᵀ) (symmetrized). Needs Hᵣ ≻ 0.

## Thresholds (`rhh.thresholds`)
Bisection on sign(λ_min(Hᵣ(s))) with caching. A located s_lo is a verified violation point *at that working precision*;
the supremum could be larger if further sign changes exist (scan on (−0.98, 0] at r = 10 found none).
