# Overview and status

## Claim of the paper (precisely)
Let ξ(s) = ½ s(s−1) π^(−s/2) Γ(s/2) ζ(s), Ξ(z) = ξ(½+z), G(w) = Ξ(√w)/Ξ(0) = ∏(1 + aₙw),
aₙ = −zₙ⁻², pₖ = Σ aₙᵏ, cₖ = pₖ₊₁, Hᵣ = (pᵢ₊ⱼ₊₁), Kᵣ = (pᵢ₊ⱼ₊₂) (0 ≤ i,j ≤ r).

**Theorem (equivalence).** RH ⇔ Hᵣ ⪰ 0 and Kᵣ ⪰ 0 for all r ⇔ (cₖ) is a Stieltjes moment sequence.
Single family suffices (Hamburger argument). Heat-flow version: Λ\* = inf{s : Hᵣ(s) ⪰ 0 ∀r}.

**This is a reformulation, not a proof of RH.** Positivity for *every* r is unproven. No finite
computation can establish it; a finite computation can only (a) fail, giving a counterexample to RH,
or (b) succeed, giving evidence.

## Status table

| Component | Status |
|---|---|
| Equivalence theorems (paper §3–§5, §11) | Proved in the paper (human proof) |
| Closed moment hierarchy dpₖ/ds (paper §12) | Proved in the paper; verified symbolically and by finite differences here |
| Closed form of pₖ (polygamma, ζ′/ζ) | Proved in the paper; agrees with the moment route to ≈ 10⁻¹¹⁴ relative (k ≤ 3, 120 digits) (`results/closed_form.json`) |
| Hᵣ, Kᵣ ≻ 0 for r ≤ 24 at s = 0 | **Conditional certificate** (`results/certificates.json`): rigorous given an *empirical* enclosure of pₖ |
| Gauss-node recovery of γ₁ (27 digits at r = 12) | Numerical; consequence of RH, consistent with data |
| Finite algebra in Lean (`lean/RHHankel/Basic.lean`) | Provided |
| Exact rational minors in Lean (`Certificate.lean`) | Auto-generated; the identical statements are also evaluated in Python by `tests/test_certificate.py` |
| Hamburger/Stieltjes theorems in Lean | **Not formalized** (not in Mathlib) |
| Fully rigorous (ball arithmetic) certificate | **Not done**; see `04-certificates.md` |
