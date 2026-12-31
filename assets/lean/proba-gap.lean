import Mathlib
/-! Why the square? The area between the two cumulative curves, taken WITHOUT the square.
It is the mean distance between a draw of the forecast and the reading, so it is never smaller than the
absolute error of the central value. For a bell curve it is always larger: any spread would be punished. -/

namespace PlainGap

open MeasureTheory Set Real ProbabilityTheory
open scoped NNReal

/-- 1 once `t` has reached the value `a`, 0 before. -/
noncomputable def step (a t : ℝ) : ℝ := if a ≤ t then 1 else 0

/-- Distribution function of a law. -/
noncomputable def F (μ : Measure ℝ) (t : ℝ) : ℝ := ∫ x, step x t ∂μ

lemma sq_sub_step (a b t : ℝ) :
    (step a t - step b t) ^ 2 = (Ico (min a b) (max a b)).indicator (fun _ => (1 : ℝ)) t := by
  have hm : (t ∈ Ico (min a b) (max a b)) ↔ ((a ≤ t ∨ b ≤ t) ∧ (¬ a ≤ t ∨ ¬ b ≤ t)) := by
    simp [mem_Ico, min_le_iff, lt_max_iff, not_le]
  rw [indicator_apply]
  unfold step
  by_cases ha : a ≤ t <;> by_cases hb : b ≤ t <;> simp [hm, ha, hb]

lemma integrable_sq (a b : ℝ) : Integrable (fun t => (step a t - step b t) ^ 2) := by
  have h : (fun t => (step a t - step b t) ^ 2)
      = (Ico (min a b) (max a b)).indicator (fun _ => (1 : ℝ)) := funext (sq_sub_step a b)
  rw [h]
  exact (continuous_const.integrableOn_Icc.mono_set Ico_subset_Icc_self).integrable_indicator
    measurableSet_Ico

lemma one_value (a b : ℝ) : ∫ t, (step a t - step b t) ^ 2 = |a - b| := by
  simp_rw [sq_sub_step]
  rw [integral_indicator measurableSet_Ico, setIntegral_const, smul_eq_mul, mul_one,
    Real.volume_real_Ico_of_le min_le_max, max_sub_min_eq_abs']

lemma measurable_step : Measurable (fun p : ℝ × ℝ => step p.1 p.2) := by
  unfold step
  exact Measurable.ite (measurableSet_le measurable_fst measurable_snd) measurable_const
    measurable_const

/-- at one value `t`, the gap between the two curves is the share of draws that lie on the other side -/
lemma gap_at (μ : Measure ℝ) [IsProbabilityMeasure μ] (y t : ℝ) :
    |F μ t - step y t| = ∫ x, (step x t - step y t) ^ 2 ∂μ := by
  have m : Measurable (fun x : ℝ => step x t) := measurable_step.comp (measurable_id.prodMk measurable_const)
  have hi : Integrable (fun x => step x t) μ := by
    refine Integrable.of_bound m.aestronglyMeasurable 1 (ae_of_all _ fun x => ?_)
    show ‖step x t‖ ≤ 1
    unfold step; split_ifs <;> simp
  have h1 : F μ t - step y t = ∫ x, (step x t - step y t) ∂μ := by
    rw [integral_sub hi (integrable_const _)]; simp [F]
  by_cases h : y ≤ t
  · have e : ∀ x, (step x t - step y t) ^ 2 = -(step x t - step y t) := by
      intro x; unfold step; by_cases hx : x ≤ t <;> simp [h, hx]
    simp_rw [e]
    rw [integral_neg, ← h1, abs_of_nonpos]
    rw [h1]
    refine integral_nonpos fun x => ?_
    show step x t - step y t ≤ 0
    unfold step; by_cases hx : x ≤ t <;> simp [h, hx]
  · have e : ∀ x, (step x t - step y t) ^ 2 = step x t - step y t := by
      intro x; unfold step; by_cases hx : x ≤ t <;> simp [h, hx]
    simp_rw [e]
    rw [← h1, abs_of_nonneg]
    rw [h1]
    refine integral_nonneg fun x => ?_
    show 0 ≤ step x t - step y t
    unfold step; by_cases hx : x ≤ t <;> simp [h, hx]

/-- The area between the two curves, without the square, is the mean distance to the reading. -/
theorem area_without_square (μ : Measure ℝ) [IsProbabilityMeasure μ] (hμ : Integrable (fun x => x) μ)
    (y : ℝ) : ∫ t, |F μ t - step y t| = ∫ x, |x - y| ∂μ := by
  have hy : Integrable (fun x => |x - y|) μ := (hμ.sub (integrable_const y)).abs
  have meas : Measurable (fun q : ℝ × ℝ => (step q.1 q.2 - step y q.2) ^ 2) := by
    have c : Measurable (fun q : ℝ × ℝ => step y q.2) :=
      measurable_step.comp (measurable_const.prodMk measurable_snd)
    exact (measurable_step.sub c).pow_const 2
  have hint : Integrable (Function.uncurry fun (x t : ℝ) => (step x t - step y t) ^ 2)
      (μ.prod volume) := by
    refine (integrable_prod_iff meas.aestronglyMeasurable).mpr ⟨ae_of_all _ fun x => ?_, ?_⟩
    · exact integrable_sq x y
    · refine hy.mono' meas.aestronglyMeasurable.norm.integral_prod_right' (ae_of_all _ fun x => ?_)
      rw [Real.norm_of_nonneg (integral_nonneg fun t => norm_nonneg _)]
      refine le_of_eq ?_
      rw [← one_value x y]
      refine integral_congr_ae (ae_of_all _ fun t => ?_)
      exact Real.norm_of_nonneg (sq_nonneg _)
  simp_rw [gap_at μ y]
  rw [← integral_integral_swap hint]
  simp_rw [one_value]

/-- Never smaller than the absolute error of the mean forecast. -/
theorem never_smaller (μ : Measure ℝ) [IsProbabilityMeasure μ] (hμ : Integrable (fun x => x) μ)
    (y : ℝ) : |∫ x, x ∂μ - y| ≤ ∫ t, |F μ t - step y t| := by
  rw [area_without_square μ hμ y]
  have h : ∫ x, x ∂μ - y = ∫ x, (x - y) ∂μ := by
    rw [integral_sub hμ (integrable_const y)]; simp
  rw [h]
  exact abs_integral_le_integral_abs

/-- With no spread the area is the absolute error itself. -/
theorem no_spread (m y : ℝ) : ∫ t, |F (Measure.dirac m) t - step y t| = |m - y| := by
  have hm : Integrable (fun x : ℝ => x) (Measure.dirac m) := integrable_dirac (by simp)
  rw [area_without_square _ hm y, integral_dirac]

lemma integrable_bell (m : ℝ) (v : ℝ≥0) : Integrable (fun x : ℝ => x) (gaussianReal m v) :=
  (memLp_id_gaussianReal (μ := m) (v := v) 1).integrable le_rfl

/-- For a bell curve with any spread, the area is strictly larger than the absolute error of its centre:
without the square, the best forecast would always be the one that hides its doubt. -/
theorem any_spread_is_punished (m y : ℝ) (v : ℝ≥0) (hv : v ≠ 0) :
    |m - y| < ∫ t, |F (gaussianReal m v) t - step y t| := by
  have hm := integrable_bell m v
  have hy : Integrable (fun x => x - y) (gaussianReal m v) := hm.sub (integrable_const y)
  have hn : Integrable (fun x => -(x - y)) (gaussianReal m v) := hy.neg
  have mean : ∫ x, (x - y) ∂(gaussianReal m v) = m - y := by
    rw [integral_sub hm (integrable_const y)]; simp [integral_id_gaussianReal]
  rw [area_without_square _ hm y]
  have low : (gaussianReal m v) (Iio y) ≠ 0 := fun h => by
    have := (gaussianReal_absolutelyContinuous' m hv) h
    simp at this
  have up : (gaussianReal m v) (Ioi y) ≠ 0 := fun h => by
    have := (gaussianReal_absolutelyContinuous' m hv) h
    simp at this
  have a1 : m - y < ∫ x, |x - y| ∂(gaussianReal m v) := by
    rw [← mean]
    refine lt_of_le_of_ne (integral_mono hy hy.abs fun x => le_abs_self _) fun h => low ?_
    have z : ∫ x, (|x - y| - (x - y)) ∂(gaussianReal m v) = 0 := by
      rw [integral_sub hy.abs hy, h, sub_self]
    have z' := (integral_eq_zero_iff_of_nonneg (fun x => sub_nonneg.mpr (le_abs_self (x - y)))
      (hy.abs.sub hy)).mp z
    refine measure_mono_null (fun x hx => ?_) (ae_iff.mp z')
    have hx' : x < y := hx
    show ¬ (|x - y| - (x - y) = 0)
    rw [abs_of_neg (by linarith)]
    intro q; linarith
  have a2 : -(m - y) < ∫ x, |x - y| ∂(gaussianReal m v) := by
    rw [← mean, ← integral_neg]
    refine lt_of_le_of_ne (integral_mono hn hy.abs fun x => neg_le_abs _) fun h => up ?_
    have z : ∫ x, (|x - y| - -(x - y)) ∂(gaussianReal m v) = 0 := by
      rw [integral_sub hy.abs hn, h, sub_self]
    have z' := (integral_eq_zero_iff_of_nonneg (fun x => sub_nonneg.mpr (neg_le_abs (x - y)))
      (hy.abs.sub hn)).mp z
    refine measure_mono_null (fun x hx => ?_) (ae_iff.mp z')
    have hx' : y < x := hx
    show ¬ (|x - y| - -(x - y) = 0)
    rw [abs_of_pos (by linarith)]
    intro q; linarith
  exact abs_lt.mpr ⟨by linarith, a1⟩

end PlainGap
#print axioms PlainGap.any_spread_is_punished
#print axioms PlainGap.never_smaller
