import Mathlib

namespace SchwarzschildODE

noncomputable section

def radius (C x : ℝ) : ℝ := x - C / (6 * x ^ 2)

def fieldValue (C x : ℝ) : ℝ := x ^ 2 + C / (3 * x)

def radiusSlope (C x : ℝ) : ℝ := 1 + C / (3 * x ^ 3)

theorem hasDerivAt_radius (C : ℝ) {x : ℝ} (hx : x ≠ 0) :
    HasDerivAt (radius C) (radiusSlope C x) x := by
  have h := (hasDerivAt_id x).sub ((hasDerivAt_const x C).fun_div
    (HasDerivAt.const_mul 6 ((hasDerivAt_id x).pow 2))
    (mul_ne_zero (by norm_num) (pow_ne_zero 2 hx)))
  apply h.congr_deriv
  change 1 - (0 * (6 * x ^ 2) - C * (6 * (2 * x ^ 1 * 1))) /
    (6 * x ^ 2) ^ 2 = 1 + C / (3 * x ^ 3)
  field_simp [hx]
  ring

theorem radiusSlope_eq (C : ℝ) {x : ℝ} (hx : x ≠ 0) :
    radiusSlope C x = fieldValue C x / x ^ 2 := by
  unfold radiusSlope fieldValue
  field_simp [hx]

theorem hasDerivAt_fieldValue (C : ℝ) {x : ℝ} (hx : x ≠ 0) :
    HasDerivAt (fieldValue C) (2 * radius C x) x := by
  have h := ((hasDerivAt_id x).pow 2).add ((hasDerivAt_const x C).fun_div
    (HasDerivAt.const_mul 3 (hasDerivAt_id x)) (mul_ne_zero (by norm_num) hx))
  apply h.congr_deriv
  change 2 * x ^ 1 * 1 + (0 * (3 * x) - C * (3 * 1)) / (3 * x) ^ 2 =
    2 * (x - C / (6 * x ^ 2))
  field_simp [hx]
  ring

theorem hasDerivAt_radiusSlope (C : ℝ) {x : ℝ} (hx : x ≠ 0) :
    HasDerivAt (radiusSlope C) (-C / x ^ 4) x := by
  have h := (hasDerivAt_const x (1 : ℝ)).add ((hasDerivAt_const x C).fun_div
    (HasDerivAt.const_mul 3 ((hasDerivAt_id x).pow 3))
    (mul_ne_zero (by norm_num) (pow_ne_zero 3 hx)))
  apply h.congr_deriv
  change 0 + (0 * (3 * x ^ 3) - C * (3 * (3 * x ^ 2 * 1))) /
    (3 * x ^ 3) ^ 2 = -C / x ^ 4
  field_simp [hx]
  ring

theorem fieldValue_sub_radius_sq (C : ℝ) {x : ℝ} (hx : x ≠ 0) :
    fieldValue C x - (radius C x) ^ 2 = 2 * C / (3 * x) - C ^ 2 / (36 * x ^ 4) := by
  unfold fieldValue radius
  field_simp [hx]
  ring


open Filter Topology

theorem tendsto_fieldValue_sub_radius_sq (C : ℝ) :
    Tendsto (fun x => fieldValue C x - (radius C x) ^ 2) atTop (𝓝 0) := by
  have hi : Tendsto (fun x : ℝ => x⁻¹) atTop (𝓝 0) := tendsto_inv_atTop_zero
  have h := (hi.const_mul (2 * C / 3)).sub ((hi.pow 4).const_mul (C ^ 2 / 36))
  apply (show Tendsto (fun x : ℝ => (2 * C / 3) * x⁻¹ - (C ^ 2 / 36) * (x⁻¹) ^ 4)
    atTop (𝓝 0) by simpa using h).congr'
  filter_upwards [eventually_gt_atTop (0 : ℝ)] with x hx
  rw [fieldValue_sub_radius_sq C hx.ne']
  field_simp [hx.ne']

theorem hasDerivAt_radialSlope (C : ℝ) {x : ℝ} (hx : x ≠ 0)
    (hp : radiusSlope C x ≠ 0) :
    HasDerivAt (fun y => 2 * radius C y / radiusSlope C y)
      (2 + 2 * C * radius C x / (fieldValue C x) ^ 2) x := by
  have h := (HasDerivAt.const_mul 2 (hasDerivAt_radius C hx)).fun_div
    (hasDerivAt_radiusSlope C hx) hp
  apply h.congr_deriv
  change ((2 * radiusSlope C x) * radiusSlope C x -
    (2 * radius C x) * (-C / x ^ 4)) / (radiusSlope C x) ^ 2 = _
  rw [radiusSlope_eq C hx] at hp ⊢
  have hf : fieldValue C x ≠ 0 := by
    intro hf
    simp [hf] at hp
  field_simp [hx, hf]
  ring

theorem radial_equation (C : ℝ) {x : ℝ} (hx : x ≠ 0)
    (hr : radius C x ≠ 0) (hp : radiusSlope C x ≠ 0) :
    deriv (fun y => 2 * radius C y / radiusSlope C y) x / radiusSlope C x -
        (2 * radius C x / radiusSlope C x) / radius C x =
      C * (2 * radius C x / radiusSlope C x) / (fieldValue C x) ^ 2 := by
  rw [(hasDerivAt_radialSlope C hx hp).deriv]
  have hf : fieldValue C x ≠ 0 := by
    intro hf
    rw [radiusSlope_eq C hx, hf, zero_div] at hp
    exact hp rfl
  field_simp [hr, hp, hf]
  ring

end

end SchwarzschildODE
