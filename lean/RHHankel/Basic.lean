/-
  RHHankel/Basic.lean — Lean 4 / Mathlib companion to
  "A Moment–Hankel Reformulation of the Riemann Hypothesis" (A. Issa).

  Formalized here (finite and algebraic parts of the paper):
    * Hankel quadratic forms of a finite family of reals (finite version of "RH ⇒ H_r, K_r ⪰ 0"),
    * Taylor-coefficient forms of det H₁ and det K₁,
    * the conjugate-pair contribution and the finite counterexample,
    * the two-point identity behind the heat-flow sum rule.
  The Hamburger/Stieltjes equivalence itself is the open formalization target.
-/
import Mathlib

open Finset

namespace RHHankel

/-- Power sums `p_k = ∑ aₙᵏ` of a finite family. -/
def psum {N : ℕ} (a : Fin N → ℝ) (k : ℕ) : ℝ := ∑ n, a n ^ k

/-- Hankel quadratic form with shift `s`:
`∑ᵢⱼ cᵢ cⱼ p_{i+j+s} = ∑ₙ aₙˢ (∑ⱼ cⱼ aₙʲ)²`  (`s = 1`: `H_r`, `s = 2`: `K_r`). -/
theorem hankel_form_eq {N r : ℕ} (a : Fin N → ℝ) (c : Fin (r + 1) → ℝ) (s : ℕ) :
    ∑ i : Fin (r + 1), ∑ j : Fin (r + 1), c i * c j * psum a ((i : ℕ) + (j : ℕ) + s)
      = ∑ n : Fin N, a n ^ s * (∑ j : Fin (r + 1), c j * a n ^ (j : ℕ)) ^ 2 := by
  calc ∑ i : Fin (r + 1), ∑ j : Fin (r + 1), c i * c j * psum a ((i : ℕ) + (j : ℕ) + s)
      = ∑ i : Fin (r + 1), ∑ j : Fin (r + 1), ∑ n : Fin N,
          c i * c j * a n ^ ((i : ℕ) + (j : ℕ) + s) := by
        refine Finset.sum_congr rfl (fun i _ => Finset.sum_congr rfl (fun j _ => ?_))
        unfold psum
        rw [Finset.mul_sum]
    _ = ∑ i : Fin (r + 1), ∑ n : Fin N, ∑ j : Fin (r + 1),
          c i * c j * a n ^ ((i : ℕ) + (j : ℕ) + s) := by
        refine Finset.sum_congr rfl (fun i _ => ?_)
        exact Finset.sum_comm
    _ = ∑ n : Fin N, ∑ i : Fin (r + 1), ∑ j : Fin (r + 1),
          c i * c j * a n ^ ((i : ℕ) + (j : ℕ) + s) := Finset.sum_comm
    _ = ∑ n : Fin N, a n ^ s * (∑ j : Fin (r + 1), c j * a n ^ (j : ℕ)) ^ 2 := by
        refine Finset.sum_congr rfl (fun n _ => ?_)
        rw [sq, Finset.sum_mul_sum, Finset.mul_sum]
        refine Finset.sum_congr rfl (fun i _ => ?_)
        rw [Finset.mul_sum]
        refine Finset.sum_congr rfl (fun j _ => ?_)
        ring

/-- Finite version of "RH ⇒ H_r ⪰ 0" (shift 1), for nonnegative parameters. -/
theorem hankelH_form_nonneg {N r : ℕ} (a : Fin N → ℝ) (ha : ∀ n, 0 ≤ a n)
    (c : Fin (r + 1) → ℝ) :
    0 ≤ ∑ i : Fin (r + 1), ∑ j : Fin (r + 1),
        c i * c j * psum a ((i : ℕ) + (j : ℕ) + 1) := by
  rw [hankel_form_eq a c 1]
  exact Finset.sum_nonneg (fun n _ => mul_nonneg (pow_nonneg (ha n) 1) (sq_nonneg _))

/-- Finite version of "RH ⇒ K_r ⪰ 0" (shift 2). -/
theorem hankelK_form_nonneg {N r : ℕ} (a : Fin N → ℝ) (ha : ∀ n, 0 ≤ a n)
    (c : Fin (r + 1) → ℝ) :
    0 ≤ ∑ i : Fin (r + 1), ∑ j : Fin (r + 1),
        c i * c j * psum a ((i : ℕ) + (j : ℕ) + 2) := by
  rw [hankel_form_eq a c 2]
  exact Finset.sum_nonneg (fun n _ => mul_nonneg (pow_nonneg (ha n) 2) (sq_nonneg _))

/-! ### Coefficient forms of the first Hankel determinants -/

/-- `det H₁ = p₁p₃ − p₂²` in Taylor variables `x=γ₁, y=γ₂, z=γ₃`. -/
theorem detH1_gamma (x y z : ℝ) :
    x * (x ^ 3 - 3 * x * y + 3 * z) - (x ^ 2 - 2 * y) ^ 2
      = x ^ 2 * y + 3 * x * z - 4 * y ^ 2 := by
  ring

/-- `det K₁ = p₂p₄ − p₃²` in Taylor variables `x,y,z,t = γ₁..γ₄`. -/
theorem detK1_gamma (x y z t : ℝ) :
    (x ^ 2 - 2 * y) * (x ^ 4 - 4 * x ^ 2 * y + 2 * y ^ 2 + 4 * x * z - 4 * t)
        - (x ^ 3 - 3 * x * y + 3 * z) ^ 2
      = -2 * x ^ 3 * z + x ^ 2 * y ^ 2 - 4 * x ^ 2 * t + 10 * x * y * z
          - 4 * y ^ 3 + 8 * y * t - 9 * z ^ 2 := by
  ring

/-! ### Conjugate pair and the finite counterexample -/

/-- Two-point contribution `a·ā·(a−ā)² = −4v²(u²+v²)` for `a = u + iv`. -/
theorem conj_pair_term (u v : ℝ) :
    ((u : ℂ) + (v : ℂ) * Complex.I) * ((u : ℂ) - (v : ℂ) * Complex.I) *
        (((u : ℂ) + (v : ℂ) * Complex.I) - ((u : ℂ) - (v : ℂ) * Complex.I)) ^ 2
      = -4 * (v : ℂ) ^ 2 * ((u : ℂ) ^ 2 + (v : ℂ) ^ 2) := by
  linear_combination
    (4 * (v : ℂ) ^ 2 * ((u : ℂ) ^ 2 - (v : ℂ) ^ 2 * (Complex.I ^ 2 - 1))) * Complex.I_sq

/-- Power sums of the finite example `a = (1, i/2, −i/2)`. -/
theorem counterexample_power_sums :
    ((1 : ℂ) ^ 2 + (Complex.I / 2) ^ 2 + (-Complex.I / 2) ^ 2 = 1 / 2) ∧
    ((1 : ℂ) ^ 3 + (Complex.I / 2) ^ 3 + (-Complex.I / 2) ^ 3 = 1) ∧
    ((1 : ℂ) ^ 4 + (Complex.I / 2) ^ 4 + (-Complex.I / 2) ^ 4 = 9 / 8) := by
  refine ⟨?_, ?_, ?_⟩
  · linear_combination (1 / 2 : ℂ) * Complex.I_sq
  · ring
  · linear_combination ((Complex.I ^ 2 - 1) / 8 : ℂ) * Complex.I_sq

/-- Determinants for `p = (1, 1/2, 1, 9/8)`: `det H₁ = 3/4 > 0`, `det K₁ = −7/16 < 0`. -/
theorem counterexample_dets :
    (1 : ℚ) * 1 - (1 / 2) ^ 2 = 3 / 4 ∧ (1 / 2 : ℚ) * (9 / 8) - 1 ^ 2 = -7 / 16 := by
  constructor <;> norm_num

/-! ### Two-point identity behind the finite heat-flow sum rule

For `x ≠ y`, `x/(x−y) + y/(y−x) = 1`; pairing `(n,m)` with `(m,n)` gives `N(N−1)/2`,
hence `d/dτ ∑ xₙ = −2N − 8·N(N−1)/2 = −4N² + 2N`. -/
theorem pair_identity (x y : ℝ) (hxy : x ≠ y) : x / (x - y) + y / (y - x) = 1 := by
  have h1 : x - y ≠ 0 := sub_ne_zero.mpr hxy
  have h2 : y - x ≠ 0 := sub_ne_zero.mpr (Ne.symm hxy)
  rw [div_add_div _ _ h1 h2, div_eq_one_iff_eq (mul_ne_zero h1 h2)]
  ring

/-- Arithmetic of the finite sum rule. -/
theorem sum_rule_arithmetic (N : ℕ) :
    (-2 * (N : ℝ) - 8 * ((N : ℝ) * ((N : ℝ) - 1) / 2)) = -4 * (N : ℝ) ^ 2 + 2 * N := by
  ring

end RHHankel
