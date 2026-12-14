# Lean 4 formalization

Directory `lean/`:

| File | Content |
|---|---|
| `RHHankel/Basic.lean` | Hankel form identity `hankel_form_eq`, PSD of Hᵣ/Kᵣ for finite nonnegative families, Taylor-coefficient forms of det H₁, det K₁, conjugate-pair term, finite counterexample (p = (1, ½, 1, 9/8): det H₁ = 3/4 > 0, det K₁ = −7/16 < 0), two-point identity behind the finite heat-flow sum rule |
| `RHHankel/Certificate.lean` | Auto-generated: `minor_H_m`, `minor_K_m` (m ≤ 4), positivity of exact rational minors by `norm_num` |
| `RHHankel.lean` | root module |

**Not formalized:** Hamburger/Stieltjes theorems and the analytic continuation of the pole argument (not in Mathlib). This is the real formalization target.

## Build
See `lean/README.md` (recommended: `lake new rhhankel math`, copy the two files, `lake exe cache get`, `lake build`).
Regenerate `Certificate.lean` with `python scripts/reproduce.py certify`.
