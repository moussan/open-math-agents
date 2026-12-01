import Mathlib

namespace SchwarzschildODE

/-- The radial first integral has zero derivative wherever the radius and the field
are nonzero. Here `P` denotes the first derivative of `W`. -/
theorem hasDerivAt_firstIntegral
    {W P : ℝ → ℝ} {C r : ℝ} (hr : r ≠ 0) (hw : W r ≠ 0)
    (hW : HasDerivAt W (P r) r)
    (hP : HasDerivAt P (P r / r + C * P r / (W r) ^ 2) r) :
    HasDerivAt (fun x => W x * P x / (2 * x) - (P x + C / W x) ^ 2 / 4) 0 r := by
  have hden : HasDerivAt (fun x : ℝ => 2 * x) (2 * 1) r :=
    HasDerivAt.const_mul 2 (hasDerivAt_id r)
  have h2r : (2 : ℝ) * r ≠ 0 := mul_ne_zero (by norm_num) hr
  have hleft := (hW.mul hP).fun_div hden h2r
  have hquot := (hasDerivAt_const r C).fun_div hW hw
  have hright := ((hP.add hquot).pow 2).div_const 4
  apply (hleft.sub hright).congr_deriv
  change ((P r * P r + W r * (P r / r + C * P r / (W r) ^ 2)) * (2 * r) -
      (W r * P r) * (2 * 1)) / (2 * r) ^ 2 -
      2 * (P r + C / W r) ^ 1 * ((P r / r + C * P r / (W r) ^ 2) +
        (0 * W r - C * P r) / (W r) ^ 2) / 4 = 0
  field_simp [hr, hw] <;> ring

end SchwarzschildODE
