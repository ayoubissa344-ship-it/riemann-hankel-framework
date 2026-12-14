# Mathematics

Notation as in `01-overview.md`. Section numbers refer to `paper/main.tex`.

## 2. Canonical product
Ξ is even, entire, of order 1 with Ξ(0) ≠ 0. Hence G(w) = Ξ(√w)/Ξ(0) is entire of order ½ and genus 0:
G(w) = ∏ₙ(1 + aₙw), Σ|aₙ| < ∞. RH ⇔ every aₙ > 0 (equivalently zₙ ∈ iℝ).
Newton's identities link pₖ to the Taylor coefficients γₖ of G:
log G = Σₖ (−1)ᵏ⁺¹ pₖ wᵏ / k, so pₖ is computed by the recursion implemented in `rhh.kernel.power_sums_from_moments`.

## 3. Stieltjes–Hankel criterion
Quadratic-form identity (formalized in Lean as `hankel_form_eq`):

    Σᵢⱼ cᵢcⱼ pᵢ₊ⱼ₊ₛ = Σₙ aₙˢ (Σⱼ cⱼ aₙʲ)²      (s = 1: Hᵣ,  s = 2: Kᵣ).

* RH ⇒ aₙ > 0 ⇒ both forms ≥ 0. (finite version: `hankelH_form_nonneg`, `hankelK_form_nonneg`)
* Converse: Hamburger/Stieltjes moment theorem produces a measure μ with moments cₖ; the pole structure
  of the logarithmic derivative of the canonical product forces μ = Σ aₙ δ_{aₙ} with aₙ real, and the compact-support
  argument excludes negative aₙ (a negative aₙ would give a real zero of ζ in (0,1)).

## 5. Vandermonde structure
Under RH: det Hᵣ = Σ_{|S|=r+1} (∏_{n∈S} aₙ) · V(a_S)², with V the Vandermonde. Strict positivity ⇒ infinitely many aₙ.

## 6. Recovery of the largest parameter
Under RH, pₖ₊₁/pₖ ↓ a₁ (log-convexity) with error O((a₂/a₁)ᵏ) (`results/ratios.json`, Fig. 5).

## 11. Heat flow and Λ
Ξₛ(z) = 2∫₀^∞ e^{su²} Φ(u) cosh(zu) du, Φ > 0 (Riemann kernel). Titchmarsh scaling: Rodgers–Tao t = 4s, Λ\* = Λ/4.
**Theorem.** All zeros of x ↦ Ξₛ(ix) are real ⇔ Hᵣ(s) ⪰ 0 ∀r. Hence Λ\* = inf{s : Hᵣ(s) ⪰ 0 ∀r}.

**Closed hierarchy (unconditional).**

    dpₖ/ds = −(4k² + 2k) pₖ₊₁ + 4k Σ_{i=1}^{k} pᵢ pₖ₊₁₋ᵢ .

Check k = 1: dp₁/ds = 4p₁² − 6p₂ = ½ Var_s(u²) > 0.
Implementation: `rhh.hierarchy`; symbolic and finite-difference tests in `tests/test_rhh.py`.

## 12. Recovery of low zeros
Under RH, μ = Σ aₙδ_{aₙ} is positive on [0, a₁]. The (r+1)-point Gauss nodes are the eigenvalues of Hᵣ⁻¹Kᵣ
(through Cholesky: L⁻¹ Kᵣ L⁻ᵀ). Cauchy interlacing gives, for every j ≤ r+1,

    γⱼ⁽ʳ⁾ ≥ γⱼ⁽ʳ⁺¹⁾ ≥ γⱼ ,        γⱼ⁽ʳ⁾ = (xⱼ⁽ʳ⁾)^(−1/2).

This monotonicity is a *falsifiable finite consequence of RH*, tested in `test_gauss_nodes_one_sided_monotone`.

## 13. Hankel thresholds
sᵣ = sup{s : Hᵣ(s) not PSD}. Nondecreasing, limit Λ\*. Computed: s₁₀ ≈ −0.990.
Because Rodgers–Tao prove Λ ≥ 0 (so Λ\* ≥ 0), these negative thresholds are *consistent but weaker than known results*.
