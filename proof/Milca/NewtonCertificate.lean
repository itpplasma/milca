import Mathlib.Topology.MetricSpace.Contracting
import Mathlib.Analysis.Normed.Operator.Basic
import Mathlib.Analysis.SpecialFunctions.Sqrt
import Mathlib.Tactic

set_option autoImplicit false

/-!
# A posteriori Newton certificate with a soft mode

Abstract lemmas behind `docs/resonant-boundary-certificate.md`. `F` is a residual
map between normed spaces, `σ` a lower bound of its linearisation `J` (for a
flux-surface residual `σ = min |m ι - n|`), `K` a bound of the Taylor remainder.

- `error_le_residual_div`: linear amplification, `‖v‖ ≤ ‖J v‖ / σ`.
- `residual_gap`: a zero of `F` lies within `(σ - √(σ² - 2Kρ))/K` of the
  candidate or beyond `(σ + √(σ² - 2Kρ))/K`, with `ρ = ‖F x‖`.
- `error_le_two_residual_div`: a zero within `σ/K` lies within `2ρ/σ`.
- `newton_certificate`: existence and uniqueness of a zero in a ball where the
  simplified Newton map `x ↦ x - A (F x)` contracts.

The hypotheses are premises. Nothing here checks them for a computed state.
-/

namespace Milca

open Metric Set

variable {E G : Type*} [NormedAddCommGroup E] [NormedAddCommGroup G]

/-- Linear amplification: a residual `J v` bounds the error `v` only through `1/σ`. -/
theorem error_le_residual_div (J : E → G) {σ : ℝ} (hσ : 0 < σ)
    (hJ : ∀ v, σ * ‖v‖ ≤ ‖J v‖) (v : E) : ‖v‖ ≤ ‖J v‖ / σ := by
  rw [le_div_iff₀ hσ]
  linarith [hJ v]

/-- Scalar dichotomy for `σ e ≤ ρ + K e²/2`. -/
theorem quadratic_gap {σ K ρ e : ℝ} (hK : 0 < K) (hD : 2 * K * ρ ≤ σ ^ 2)
    (h : σ * e ≤ ρ + K / 2 * e ^ 2) :
    e ≤ (σ - √(σ ^ 2 - 2 * K * ρ)) / K ∨ (σ + √(σ ^ 2 - 2 * K * ρ)) / K ≤ e := by
  have hD0 : 0 ≤ σ ^ 2 - 2 * K * ρ := by linarith
  have hs : √(σ ^ 2 - 2 * K * ρ) ^ 2 = σ ^ 2 - 2 * K * ρ := Real.sq_sqrt hD0
  have hsq : √(σ ^ 2 - 2 * K * ρ) ^ 2 ≤ (K * e - σ) ^ 2 := by
    rw [hs]; nlinarith
  have habs : √(σ ^ 2 - 2 * K * ρ) ≤ |K * e - σ| := by
    have := sq_le_sq.mp hsq
    rwa [abs_of_nonneg (Real.sqrt_nonneg _)] at this
  rcases le_abs.mp habs with h1 | h1
  · right
    rw [div_le_iff₀ hK]; linarith
  · left
    rw [le_div_iff₀ hK]; linarith

/-- Residual inequality at a zero `xs` of `F`, with `J` bounded below by `σ`
and Taylor remainder bounded by `K/2 ‖xs - x‖²`. -/
theorem residual_inequality (F J : E → G) {σ K : ℝ} {x xs : E}
    (hJ : ∀ v, σ * ‖v‖ ≤ ‖J v‖) (hzero : F xs = 0)
    (hT : ‖F xs - F x - J (xs - x)‖ ≤ K / 2 * ‖xs - x‖ ^ 2) :
    σ * ‖xs - x‖ ≤ ‖F x‖ + K / 2 * ‖xs - x‖ ^ 2 := by
  have h1 : ‖J (xs - x)‖ ≤ ‖F x‖ + ‖F xs - F x - J (xs - x)‖ := by
    have h : J (xs - x) = -(F x) - (F xs - F x - J (xs - x)) := by rw [hzero]; abel
    calc ‖J (xs - x)‖ = ‖-(F x) - (F xs - F x - J (xs - x))‖ := congrArg norm h
      _ ≤ ‖-(F x)‖ + ‖F xs - F x - J (xs - x)‖ := norm_sub_le _ _
      _ = ‖F x‖ + ‖F xs - F x - J (xs - x)‖ := by rw [norm_neg]
  linarith [hJ (xs - x)]

/-- Gap: a zero of `F` is either within `ρ₋` of the candidate `x` or beyond `ρ₊`. -/
theorem residual_gap (F J : E → G) {σ K : ℝ} {x xs : E} (hK : 0 < K)
    (hJ : ∀ v, σ * ‖v‖ ≤ ‖J v‖) (hzero : F xs = 0)
    (hT : ‖F xs - F x - J (xs - x)‖ ≤ K / 2 * ‖xs - x‖ ^ 2)
    (hD : 2 * K * ‖F x‖ ≤ σ ^ 2) :
    ‖xs - x‖ ≤ (σ - √(σ ^ 2 - 2 * K * ‖F x‖)) / K ∨
      (σ + √(σ ^ 2 - 2 * K * ‖F x‖)) / K ≤ ‖xs - x‖ :=
  quadratic_gap hK hD (residual_inequality F J hJ hzero hT)

/-- Reliability: a zero within `σ/K` of the candidate is within `2 ‖F x‖ / σ`. -/
theorem error_le_two_residual_div (F J : E → G) {σ K : ℝ} {x xs : E} (hσ : 0 < σ)
    (hJ : ∀ v, σ * ‖v‖ ≤ ‖J v‖) (hzero : F xs = 0)
    (hT : ‖F xs - F x - J (xs - x)‖ ≤ K / 2 * ‖xs - x‖ ^ 2)
    (hnear : K * ‖xs - x‖ ≤ σ) : ‖xs - x‖ ≤ 2 * ‖F x‖ / σ := by
  have h := residual_inequality F J hJ hzero hT
  rw [le_div_iff₀ hσ]
  nlinarith [norm_nonneg (xs - x)]

/-- Banach fixed point on a closed ball, with the a posteriori radius. -/
theorem contraction_ball [CompleteSpace E] (T : E → E) (x₀ : E) {r q : ℝ}
    (hq0 : 0 ≤ q) (hq : q < 1) (hY : ‖T x₀ - x₀‖ ≤ (1 - q) * r)
    (hL : ∀ x ∈ closedBall x₀ r, ∀ y ∈ closedBall x₀ r, ‖T x - T y‖ ≤ q * ‖x - y‖) :
    ∃ x ∈ closedBall x₀ r, T x = x ∧ ‖x - x₀‖ ≤ ‖T x₀ - x₀‖ / (1 - q) ∧
      ∀ y ∈ closedBall x₀ r, T y = y → y = x := by
  have h1q : 0 < 1 - q := by linarith
  have hr : 0 ≤ r := by
    by_contra hneg
    have : (1 - q) * r < 0 := mul_neg_of_pos_of_neg h1q (not_le.mp hneg)
    linarith [norm_nonneg (T x₀ - x₀)]
  have hx₀ : x₀ ∈ closedBall x₀ r := mem_closedBall_self hr
  have hmaps : MapsTo T (closedBall x₀ r) (closedBall x₀ r) := by
    intro x hx
    have hx' : ‖x - x₀‖ ≤ r := by simpa [dist_eq_norm] using hx
    have h2 := hL x hx x₀ hx₀
    have h3 : ‖T x - x₀‖ ≤ ‖T x - T x₀‖ + ‖T x₀ - x₀‖ := by
      have : T x - x₀ = (T x - T x₀) + (T x₀ - x₀) := by abel
      rw [this]; exact norm_add_le _ _
    rw [mem_closedBall, dist_eq_norm]
    nlinarith
  have hcontr : ContractingWith ⟨q, hq0⟩ (hmaps.restrict T _ _) := by
    refine ⟨by exact_mod_cast hq, LipschitzWith.of_dist_le_mul ?_⟩
    rintro ⟨x, hx⟩ ⟨y, hy⟩
    have h := hL x hx y hy
    rw [Subtype.dist_eq, Subtype.dist_eq, dist_eq_norm, dist_eq_norm]
    exact h
  obtain ⟨x, hxs, hfix, -, -⟩ := hcontr.exists_fixedPoint'
    (isClosed_closedBall.isComplete) hmaps hx₀ (edist_ne_top _ _)
  have hfix' : T x = x := hfix
  refine ⟨x, hxs, hfix', ?_, ?_⟩
  · have h2 := hL x hxs x₀ hx₀
    have h3 : ‖x - x₀‖ ≤ ‖T x - T x₀‖ + ‖T x₀ - x₀‖ := by
      have : x - x₀ = (T x - T x₀) + (T x₀ - x₀) := by rw [hfix']; abel
      calc ‖x - x₀‖ = ‖(T x - T x₀) + (T x₀ - x₀)‖ := by rw [← this]
        _ ≤ _ := norm_add_le _ _
    rw [le_div_iff₀ h1q]
    nlinarith
  · intro y hy hfy
    have h2 := hL y hy x hxs
    rw [hfy, hfix'] at h2
    have h0 : ‖y - x‖ ≤ 0 := by nlinarith [norm_nonneg (y - x)]
    exact sub_eq_zero.mp (norm_le_zero_iff.mp h0)

/-- Newton certificate: if the simplified Newton map `x ↦ x - A (F x)` with an
injective approximate inverse `A` contracts with factor `q < 1` on the closed
ball of radius `r` about `x₀`, and `‖A (F x₀)‖ ≤ (1 - q) r`, then `F` has
exactly one zero in that ball, at distance at most `‖A (F x₀)‖ / (1 - q)`. -/
theorem newton_certificate [NormedSpace ℝ E] [NormedSpace ℝ G] [CompleteSpace E]
    (F : E → G) (A : G →L[ℝ] E) (hA : Function.Injective A) (x₀ : E) {r q : ℝ}
    (hq0 : 0 ≤ q) (hq : q < 1) (hY : ‖A (F x₀)‖ ≤ (1 - q) * r)
    (hZ : ∀ x ∈ closedBall x₀ r, ∀ y ∈ closedBall x₀ r,
      ‖(x - y) - A (F x - F y)‖ ≤ q * ‖x - y‖) :
    ∃ x ∈ closedBall x₀ r, F x = 0 ∧ ‖x - x₀‖ ≤ ‖A (F x₀)‖ / (1 - q) ∧
      ∀ y ∈ closedBall x₀ r, F y = 0 → y = x := by
  have hT0 : ‖(x₀ - A (F x₀)) - x₀‖ = ‖A (F x₀)‖ := by
    rw [show x₀ - A (F x₀) - x₀ = -(A (F x₀)) by abel, norm_neg]
  obtain ⟨x, hx, hfix, hbound, huniq⟩ :=
    contraction_ball (fun x => x - A (F x)) x₀ hq0 hq (by rw [hT0]; exact hY)
      (fun x hx y hy => by
        have : (x - A (F x)) - (y - A (F y)) = (x - y) - A (F x - F y) := by
          rw [map_sub]; abel
        rw [this]; exact hZ x hx y hy)
  have hzero : ∀ y : E, y - A (F y) = y ↔ F y = 0 := by
    intro y
    constructor
    · intro h
      have : A (F y) = 0 := by simpa using h
      exact hA (by rw [this, map_zero])
    · intro h
      simp [h]
  refine ⟨x, hx, (hzero x).mp hfix, ?_, fun y hy hFy => huniq y hy ((hzero y).mpr hFy)⟩
  simpa [hT0] using hbound

end Milca
