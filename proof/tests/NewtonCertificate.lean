import Milca

set_option autoImplicit false

namespace Milca.Test

open Metric

/-- The certificate applied to `x² = 2` at the candidate `7/5` with the
approximate inverse `5/14`: one zero within `1/50`. -/
theorem sqrt_two_certified :
    ∃ x ∈ closedBall (7 / 5 : ℝ) (1 / 50), x ^ 2 - 2 = 0 ∧ ‖x - 7 / 5‖ ≤ 1 / 69 := by
  have hA : Function.Injective ((5 / 14 : ℝ) • ContinuousLinearMap.id ℝ ℝ) := by
    intro a b h
    simp only [smul_apply, ContinuousLinearMap.id_apply, smul_eq_mul] at h
    linarith
  obtain ⟨x, hx, hzero, hbound, -⟩ := newton_certificate (fun x : ℝ => x ^ 2 - 2)
    ((5 / 14 : ℝ) • ContinuousLinearMap.id ℝ ℝ) hA (7 / 5) (r := 1 / 50) (q := 1 / 70)
    (by norm_num) (by norm_num)
    (by
      simp only [smul_apply, ContinuousLinearMap.id_apply, smul_eq_mul,
        Real.norm_eq_abs]
      rw [abs_le]; constructor <;> norm_num)
    (by
      intro x hx y hy
      rw [mem_closedBall, Real.dist_eq, abs_le] at hx hy
      simp only [smul_apply, ContinuousLinearMap.id_apply, smul_eq_mul,
        Real.norm_eq_abs]
      have h : x - y - 5 / 14 * (x ^ 2 - 2 - (y ^ 2 - 2)) = (1 - 5 / 14 * (x + y)) * (x - y) := by
        ring
      rw [h, abs_mul]
      refine mul_le_mul_of_nonneg_right ?_ (abs_nonneg _)
      rw [abs_le]; constructor <;> linarith [hx.1, hx.2, hy.1, hy.2])
  refine ⟨x, hx, hzero, hbound.trans ?_⟩
  simp only [smul_apply, ContinuousLinearMap.id_apply, smul_eq_mul,
    Real.norm_eq_abs]
  norm_num [abs_of_neg]

end Milca.Test

#print axioms Milca.newton_certificate
#print axioms Milca.residual_gap
#print axioms Milca.error_le_two_residual_div
#print axioms Milca.Test.sqrt_two_certified
