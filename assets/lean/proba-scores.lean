import Mathlib

/-!
# Scoring a probabilistic forecast: the formulas, checked with Lean 4

Page: https://www.cyrilvoyant.com/tools/probabilistic-forecast-metrics/
Score: T. Gneiting, A. E. Raftery (2007), https://doi.org/10.1198/016214506000001437

The CRPS is the area of the squared gap between two curves: the cumulative probability of the forecast,
and a step from 0 to 1 at the measurement.

1. The forecast is a list of values (draws or quantiles): CRPS from the values, link with the absolute
   error, pinball loss, Q-Q plot, hours put in the wrong order.
2. The forecast is any law with a finite mean: CRPS as a difference of two mean distances.
   Normal errors: mean CRPS = MAE * (√(1 + r²) - r / √2), with r = announced spread / true spread.
3. The MAE is never larger than the RMSE.
4. Two forecast laws, then a measurement that carries an error of its own.

How to check it: open this file in https://live.lean-lang.org, or build it with Mathlib. The lines at the
end list the axioms used by each statement: only the three standard ones of Lean, `propext`,
`Classical.choice` and `Quot.sound`. A missing step would show as `sorryAx`.
Lean checks the mathematics, not the scores measured on data.
-/

set_option linter.deprecated false
set_option linter.unusedTactic false

/-! ## 1. A forecast given as a list of values -/

namespace ProbScores

open MeasureTheory Finset

/-- 1 once `t` has reached the value `a`, 0 before. -/
noncomputable def step (a t : ℝ) : ℝ := if a ≤ t then 1 else 0

/-- Distribution function of `M` equally likely values. -/
noncomputable def cdf {M : ℕ} (x : Fin M → ℝ) (t : ℝ) : ℝ := (1 / (M : ℝ)) * ∑ i, step (x i) t

/-- Pinball loss at level `τ`, applied to `u = measurement - quantile`. -/
noncomputable def rho (τ u : ℝ) : ℝ := u * (τ - if u < 0 then 1 else 0)

lemma sq_sub_step (a b t : ℝ) :
    (step a t - step b t) ^ 2 = (Set.Ico (min a b) (max a b)).indicator (fun _ => (1 : ℝ)) t := by
  classical
  have hm : (t ∈ Set.Ico (min a b) (max a b)) ↔ ((a ≤ t ∨ b ≤ t) ∧ (¬ a ≤ t ∨ ¬ b ≤ t)) := by
    simp [Set.mem_Ico, min_le_iff, lt_max_iff, not_le]
  rw [Set.indicator_apply]
  unfold step
  by_cases ha : a ≤ t <;> by_cases hb : b ≤ t <;> simp [hm, ha, hb]

lemma integrable_sq (a b : ℝ) : Integrable (fun t => (step a t - step b t) ^ 2) := by
  have h : (fun t => (step a t - step b t) ^ 2)
      = (Set.Ico (min a b) (max a b)).indicator (fun _ => (1 : ℝ)) := funext (sq_sub_step a b)
  rw [h]
  exact (continuous_const.integrableOn_Icc.mono_set Set.Ico_subset_Icc_self).integrable_indicator
    measurableSet_Ico

/-- A forecast without a margin: the CRPS is the absolute error. -/
theorem crps_of_one_value (a b : ℝ) : ∫ t, (step a t - step b t) ^ 2 = |a - b| := by
  simp_rw [sq_sub_step]
  rw [integral_indicator measurableSet_Ico, setIntegral_const, smul_eq_mul, mul_one,
    Real.volume_real_Ico_of_le min_le_max, max_sub_min_eq_abs']

/-- The two lemmas on finite sums, whatever their name in the version of the library. -/
lemma integrable_sum_of {ι : Type*} [Fintype ι] (f : ι → ℝ → ℝ) (hf : ∀ i, Integrable (f i)) :
    Integrable (fun t => ∑ i, f i t) := by
  first
    | exact integrable_finset_sum _ fun i _ => hf i
    | exact integrable_finsetSum _ fun i _ => hf i

lemma int_sum {ι : Type*} [Fintype ι] (f : ι → ℝ → ℝ) (hf : ∀ i, Integrable (f i)) :
    ∫ t, ∑ i, f i t = ∑ i, ∫ t, f i t := by
  first
    | exact integral_finset_sum _ fun i _ => hf i
    | exact integral_finsetSum _ fun i _ => hf i

lemma expand {ι : Type*} [Fintype ι] (w s : ι → ℝ) (hw : ∑ i, w i = 0) :
    (∑ i, w i * s i) ^ 2 = -(1 / 2) * ∑ i, ∑ j, w i * w j * (s i - s j) ^ 2 := by
  have h : ∑ i, ∑ j, w i * w j * (s i - s j) ^ 2
      = (∑ i, w i * s i ^ 2) * (∑ j, w j) - 2 * ((∑ i, w i * s i) * (∑ j, w j * s j))
        + (∑ i, w i) * (∑ j, w j * s j ^ 2) := by
    rw [sum_mul_sum, sum_mul_sum, sum_mul_sum, mul_sum, ← sum_sub_distrib, ← sum_add_distrib]
    refine sum_congr rfl fun i _ => ?_
    rw [mul_sum, ← sum_sub_distrib, ← sum_add_distrib]
    exact sum_congr rfl fun j _ => by ring
  rw [h, hw]; ring

/-- Area of a squared gap, for any weights that sum to zero. -/
theorem squared_gap {ι : Type*} [Fintype ι] (w a : ι → ℝ) (hw : ∑ i, w i = 0) :
    ∫ t, (∑ i, w i * step (a i) t) ^ 2 = -(1 / 2) * ∑ i, ∑ j, w i * w j * |a i - a j| := by
  simp_rw [fun t => expand w (fun i => step (a i) t) hw]
  rw [integral_const_mul]
  congr 1
  rw [int_sum _ (fun i => integrable_sum_of _ fun j => (integrable_sq (a i) (a j)).const_mul _)]
  refine sum_congr rfl fun i _ => ?_
  rw [int_sum _ (fun j => (integrable_sq (a i) (a j)).const_mul _)]
  exact sum_congr rfl fun j _ => by rw [integral_const_mul, crps_of_one_value]

/-- Two forecasts: area of the squared gap between their distribution functions. -/
theorem two_forecasts {M K : ℕ} (hM : 0 < M) (hK : 0 < K) (x : Fin M → ℝ) (z : Fin K → ℝ) :
    ∫ t, (cdf x t - cdf z t) ^ 2
      = (1 / ((M : ℝ) * K)) * ∑ i, ∑ j, |x i - z j|
        - (1 / (2 * (M : ℝ) ^ 2)) * ∑ i, ∑ j, |x i - x j|
        - (1 / (2 * (K : ℝ) ^ 2)) * ∑ i, ∑ j, |z i - z j| := by
  have hM' : (M : ℝ) ≠ 0 := by positivity
  have hK' : (K : ℝ) ≠ 0 := by positivity
  have hw : ∑ s, (Sum.elim (fun _ : Fin M => 1 / (M : ℝ)) (fun _ : Fin K => -(1 / (K : ℝ)))) s = 0 := by
    rw [Fintype.sum_sum_type]; simp [hM', hK']
  have e : ∀ t, cdf x t - cdf z t
      = ∑ s, (Sum.elim (fun _ : Fin M => 1 / (M : ℝ)) (fun _ : Fin K => -(1 / (K : ℝ)))) s
          * step (Sum.elim x z s) t := by
    intro t
    rw [Fintype.sum_sum_type]
    simp only [cdf, Sum.elim_inl, Sum.elim_inr, ← mul_sum]
    ring
  simp_rw [e]
  rw [squared_gap _ _ hw]
  have c : ∑ i : Fin K, ∑ j : Fin M, |z i - x j| = ∑ i, ∑ j, |x i - z j| := by
    rw [sum_comm]
    exact sum_congr rfl fun i _ => sum_congr rfl fun j _ => abs_sub_comm _ _
  simp only [Fintype.sum_sum_type, Sum.elim_inl, Sum.elim_inr, sum_add_distrib, ← mul_sum]
  rw [c]
  field_simp
  ring

lemma cdf_one (y t : ℝ) : cdf (fun _ : Fin 1 => y) t = step y t := by simp [cdf]

/-- CRPS of a list of values: mean distance to the measurement, minus half the mean distance between the values. -/
theorem crps_of_values {M : ℕ} (hM : 0 < M) (x : Fin M → ℝ) (y : ℝ) :
    ∫ t, (cdf x t - step y t) ^ 2
      = (1 / (M : ℝ)) * ∑ i, |x i - y| - (1 / (2 * (M : ℝ) ^ 2)) * ∑ i, ∑ j, |x i - x j| := by
  have h := two_forecasts hM one_pos x (fun _ : Fin 1 => y)
  simp only [cdf_one] at h
  rw [h]; simp

/-- The area of the gap itself (not squared) is only the mean distance to the measurement. -/
theorem plain_gap {M : ℕ} (hM : 0 < M) (x : Fin M → ℝ) (y : ℝ) :
    ∫ t, |cdf x t - step y t| = (1 / (M : ℝ)) * ∑ i, |x i - y| := by
  have hM' : (M : ℝ) ≠ 0 := by positivity
  have key : ∀ t, |cdf x t - step y t| = (1 / (M : ℝ)) * ∑ i, (step (x i) t - step y t) ^ 2 := by
    intro t
    have e : cdf x t - step y t = (1 / (M : ℝ)) * ∑ i, (step (x i) t - step y t) := by
      rw [sum_sub_distrib]; simp only [cdf, sum_const, card_univ, Fintype.card_fin, nsmul_eq_mul]
      field_simp
    rw [e, abs_mul, abs_of_nonneg (by positivity : (0 : ℝ) ≤ 1 / (M : ℝ))]
    congr 1
    by_cases hy : y ≤ t
    · have h : ∀ i, (step (x i) t - step y t) ^ 2 = -(step (x i) t - step y t) := by
        intro i; unfold step; by_cases hi : x i ≤ t <;> simp [hy, hi]
      rw [sum_congr rfl fun i _ => h i, sum_neg_distrib]
      refine abs_of_nonpos (sum_nonpos fun i _ => ?_)
      have := h i; nlinarith [sq_nonneg (step (x i) t - step y t)]
    · have h : ∀ i, (step (x i) t - step y t) ^ 2 = step (x i) t - step y t := by
        intro i; unfold step; by_cases hi : x i ≤ t <;> simp [hy, hi]
      rw [sum_congr rfl fun i _ => h i]
      refine abs_of_nonneg (sum_nonneg fun i _ => ?_)
      rw [← h i]; positivity
  simp_rw [key]
  rw [integral_const_mul, int_sum _ (fun i => integrable_sq _ _)]
  simp_rw [crps_of_one_value]

/-- One level only, the median: twice the pinball loss is the absolute error. -/
theorem median_only (u : ℝ) : 2 * rho (1 / 2) u = |u| := by
  unfold rho
  by_cases h : u < 0
  · rw [if_pos h, abs_of_neg h]; ring
  · rw [if_neg h, abs_of_nonneg (not_lt.mp h)]; ring

lemma two_rho (τ u : ℝ) : 2 * rho τ u = |u| + u * (2 * τ - 1) := by
  unfold rho
  by_cases h : u < 0
  · rw [if_pos h, abs_of_neg h]; ring
  · rw [if_neg h, abs_of_nonneg (not_lt.mp h)]; ring

lemma sum_levels (M : ℕ) : ∑ i ∈ range M, ((i : ℝ) + 1) = M * (M + 1) / 2 := by
  induction M with
  | zero => simp
  | succ n ih => rw [sum_range_succ, ih]; push_cast; ring

/-- Formula of the site (levels i/(M+1)): when all quantiles are equal, it gives the absolute error. -/
theorem equal_quantiles (M : ℕ) (hM : 0 < M) (u : ℝ) :
    (2 / (M : ℝ)) * ∑ i ∈ range M, rho (((i : ℝ) + 1) / (M + 1)) u = |u| := by
  have hM' : (M : ℝ) ≠ 0 := by positivity
  have h1 : (M : ℝ) + 1 ≠ 0 := by positivity
  have h : ∑ i ∈ range M, 2 * rho (((i : ℝ) + 1) / (M + 1)) u = M * |u| := by
    simp_rw [two_rho]
    rw [sum_add_distrib, ← mul_sum, sum_sub_distrib, ← mul_sum, ← sum_div, sum_levels]
    simp only [sum_const, card_range, nsmul_eq_mul, mul_one]
    field_simp
    ring
  rw [← mul_sum] at h
  have : (2 / (M : ℝ)) * ∑ i ∈ range M, rho (((i : ℝ) + 1) / (M + 1)) u
      = (2 * ∑ i ∈ range M, rho (((i : ℝ) + 1) / (M + 1)) u) / M := by ring
  rw [this, h]; field_simp

lemma sorted_sum {M : ℕ} (x : Fin M → ℝ) (hx : Monotone x) :
    ∑ i, ∑ j, |x i - x j| = 2 * ∑ k : Fin M, x k * (2 * (k : ℝ) + 1 - M) := by
  classical
  let c : Fin M → Fin M → ℝ := fun i j => (if j ≤ i then 1 else 0) - (if i ≤ j then 1 else 0)
  have hc : ∀ i j, |x i - x j| = x i * c i j + x j * c j i := by
    intro i j
    rcases lt_trichotomy i j with h | h | h
    · have := hx h.le
      simp only [c, if_pos h.le, if_neg (not_le.mpr h)]
      rw [abs_of_nonpos (by linarith)]; ring
    · subst h; simp [c]
    · have := hx h.le
      simp only [c, if_pos h.le, if_neg (not_le.mpr h)]
      rw [abs_of_nonneg (by linarith)]; ring
  have hs : ∀ i : Fin M, ∑ j, c i j = 2 * (i : ℝ) + 1 - M := by
    intro i
    have h1 : (univ.filter fun j : Fin M => j ≤ i) = Iic i := by ext; simp
    have h2 : (univ.filter fun j : Fin M => i ≤ j) = Ici i := by ext; simp
    simp only [c, sum_sub_distrib, sum_boole, h1, h2, Fin.card_Iic, Fin.card_Ici]
    rw [Nat.cast_sub i.isLt.le]; push_cast; ring
  simp_rw [hc, sum_add_distrib]
  rw [sum_comm (f := fun i j => x j * c j i)]
  simp_rw [← mul_sum, hs]
  ring

/-- Sorted values taken as quantiles at the levels (2k+1)/(2M): twice the mean pinball loss is exactly the CRPS. -/
theorem crps_from_quantiles {M : ℕ} (hM : 0 < M) (x : Fin M → ℝ) (hx : Monotone x) (y : ℝ) :
    (2 / (M : ℝ)) * ∑ k : Fin M, rho ((2 * (k : ℝ) + 1) / (2 * M)) (y - x k)
      = ∫ t, (cdf x t - step y t) ^ 2 := by
  have hM' : (M : ℝ) ≠ 0 := by positivity
  rw [crps_of_values hM, sorted_sum x hx]
  have z : ∑ k : Fin M, (2 * (k : ℝ) + 1 - M) = 0 := by
    rw [Fin.sum_univ_eq_sum_range (fun k => 2 * (k : ℝ) + 1 - M) M]
    have : ∀ k ∈ range M, 2 * (k : ℝ) + 1 - M = 2 * ((k : ℝ) + 1) - (1 + M) := fun k _ => by ring
    rw [sum_congr rfl this, sum_sub_distrib, ← mul_sum, sum_levels]
    simp only [sum_const, card_range, nsmul_eq_mul]; ring
  have t : ∀ k : Fin M, rho ((2 * (k : ℝ) + 1) / (2 * M)) (y - x k)
      = (1 / 2) * |x k - y| + (1 / (2 * M)) * (y * (2 * (k : ℝ) + 1 - M))
        - (1 / (2 * M)) * (x k * (2 * (k : ℝ) + 1 - M)) := by
    intro k
    have h := two_rho ((2 * (k : ℝ) + 1) / (2 * M)) (y - x k)
    rw [abs_sub_comm (x k) y]
    have e : 2 * ((2 * (k : ℝ) + 1) / (2 * M)) - 1 = (2 * (k : ℝ) + 1 - M) / M := by field_simp
    rw [e] at h
    have : rho ((2 * (k : ℝ) + 1) / (2 * M)) (y - x k)
        = (1 / 2) * (|y - x k| + (y - x k) * ((2 * (k : ℝ) + 1 - M) / M)) := by linarith
    rw [this]; field_simp; ring
  simp_rw [t]
  rw [sum_sub_distrib, sum_add_distrib, ← mul_sum, ← mul_sum, ← mul_sum, ← mul_sum, z]
  field_simp
  ring

/-- Mean CRPS when the measurement is drawn among `z`: a part one can improve, plus the spread of nature. -/
theorem what_remains {M K : ℕ} (hM : 0 < M) (hK : 0 < K) (x : Fin M → ℝ) (z : Fin K → ℝ) :
    (1 / (K : ℝ)) * ∑ j, ∫ t, (cdf x t - step (z j) t) ^ 2
      = (∫ t, (cdf x t - cdf z t) ^ 2) + (1 / (2 * (K : ℝ) ^ 2)) * ∑ i, ∑ j, |z i - z j| := by
  have hM' : (M : ℝ) ≠ 0 := by positivity
  have hK' : (K : ℝ) ≠ 0 := by positivity
  simp_rw [crps_of_values hM]
  rw [two_forecasts hM hK, sum_sub_distrib, ← mul_sum, sum_comm]
  simp only [sum_const, card_univ, Fintype.card_fin, nsmul_eq_mul]
  field_simp
  ring

/-- No forecast has a better mean CRPS than the true distribution. -/
theorem honest_is_best {M K : ℕ} (hM : 0 < M) (hK : 0 < K) (x : Fin M → ℝ) (z : Fin K → ℝ) :
    (1 / (K : ℝ)) * ∑ j, ∫ t, (cdf z t - step (z j) t) ^ 2
      ≤ (1 / (K : ℝ)) * ∑ j, ∫ t, (cdf x t - step (z j) t) ^ 2 := by
  rw [what_remains hM hK, what_remains hK hK]
  have h0 : ∫ t, (cdf z t - cdf z t) ^ 2 = 0 := by simp
  have h1 : 0 ≤ ∫ t, (cdf x t - cdf z t) ^ 2 := integral_nonneg fun t => sq_nonneg _
  linarith

/-- Q-Q plot of two normal laws: a straight line; the slope is the ratio of the spreads, the shift moves it sideways. -/
theorem qq_line (m b σ s z : ℝ) (hs : s ≠ 0) :
    m + σ * z = m + σ / s * ((m + b + s * z) - (m + b)) := by field_simp; ring

/-- Shuffling the hours does not change the distribution: the Q-Q plot of the whole series stays the same. -/
theorem shuffled_hours {M : ℕ} (x : Fin M → ℝ) (p : Equiv.Perm (Fin M)) (t : ℝ) :
    cdf (x ∘ p) t = cdf x t := by
  unfold cdf
  congr 1
  exact Equiv.sum_comp p (fun i => step (x i) t)

end ProbScores

/-! ## 2. A forecast given as a law -/

namespace ProbScoresLaw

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

/-- A forecast without a margin: the CRPS is the absolute error. -/
theorem one_value (a b : ℝ) : ∫ t, (step a t - step b t) ^ 2 = |a - b| := by
  simp_rw [sq_sub_step]
  rw [integral_indicator measurableSet_Ico, setIntegral_const, smul_eq_mul, mul_one,
    Real.volume_real_Ico_of_le min_le_max, max_sub_min_eq_abs']

lemma integral_gap_mul (a b y : ℝ) :
    ∫ t, (step a t - step y t) * (step b t - step y t) = 1 / 2 * (|a - y| + |b - y| - |a - b|) := by
  have h : ∀ t, (step a t - step y t) * (step b t - step y t)
      = 1 / 2 * (step a t - step y t) ^ 2 + 1 / 2 * (step b t - step y t) ^ 2
        - 1 / 2 * (step a t - step b t) ^ 2 := fun t => by ring
  have hab : Integrable (fun t => 1 / 2 * (step a t - step y t) ^ 2
      + 1 / 2 * (step b t - step y t) ^ 2) :=
    ((integrable_sq a y).const_mul _).add ((integrable_sq b y).const_mul _)
  simp_rw [h]
  rw [integral_sub hab ((integrable_sq a b).const_mul _),
    integral_add ((integrable_sq a y).const_mul _) ((integrable_sq b y).const_mul _),
    integral_const_mul, integral_const_mul, integral_const_mul, one_value, one_value, one_value]
  ring

lemma abs_gap_mul_le (a b y t : ℝ) :
    ‖(step a t - step y t) * (step b t - step y t)‖ ≤ (step a t - step y t) ^ 2 := by
  unfold step
  by_cases h1 : a ≤ t <;> by_cases h2 : b ≤ t <;> by_cases h3 : y ≤ t <;> simp [h1, h2, h3]

lemma measurable_step : Measurable (fun p : ℝ × ℝ => step p.1 p.2) := by
  unfold step
  exact Measurable.ite (measurableSet_le measurable_fst measurable_snd) measurable_const
    measurable_const

/-- For any law with a finite mean: CRPS = mean distance to the measurement - half the mean distance between two draws. -/
theorem crps_of_law (μ : Measure ℝ) [IsProbabilityMeasure μ] (hμ : Integrable (fun x => x) μ)
    (y : ℝ) :
    ∫ t, (F μ t - step y t) ^ 2
      = ∫ x, |x - y| ∂μ - 1 / 2 * ∫ p, |p.1 - p.2| ∂(μ.prod μ) := by
  have hi : ∀ t, Integrable (fun x => step x t) μ := by
    intro t
    refine Integrable.of_bound
      (measurable_step.comp (measurable_id.prodMk measurable_const)).aestronglyMeasurable 1
      (ae_of_all _ fun x => ?_)
    show ‖step x t‖ ≤ 1
    unfold step; split_ifs <;> simp
  have h1 : ∀ t, F μ t - step y t = ∫ x, (step x t - step y t) ∂μ := by
    intro t
    rw [integral_sub (hi t) (integrable_const _)]; simp [F]
  have h2 : ∀ t, (F μ t - step y t) ^ 2
      = ∫ p, (step p.1 t - step y t) * (step p.2 t - step y t) ∂(μ.prod μ) := by
    intro t
    rw [integral_prod_mul (fun x => step x t - step y t) (fun x => step x t - step y t), ← h1, sq]
  have hy : Integrable (fun x => |x - y|) μ := (hμ.sub (integrable_const y)).abs
  have i1 : Integrable (fun p : ℝ × ℝ => |p.1 - y|) (μ.prod μ) := hy.comp_fst μ
  have i2 : Integrable (fun p : ℝ × ℝ => |p.2 - y|) (μ.prod μ) := hy.comp_snd μ
  have i3 : Integrable (fun p : ℝ × ℝ => |p.1 - p.2|) (μ.prod μ) :=
    ((hμ.comp_fst μ).sub (hμ.comp_snd μ)).abs
  have meas : Measurable (fun q : (ℝ × ℝ) × ℝ =>
      (step q.1.1 q.2 - step y q.2) * (step q.1.2 q.2 - step y q.2)) := by
    have a : Measurable (fun q : (ℝ × ℝ) × ℝ => step q.1.1 q.2) :=
      measurable_step.comp ((measurable_fst.comp measurable_fst).prodMk measurable_snd)
    have b : Measurable (fun q : (ℝ × ℝ) × ℝ => step q.1.2 q.2) :=
      measurable_step.comp ((measurable_snd.comp measurable_fst).prodMk measurable_snd)
    have c : Measurable (fun q : (ℝ × ℝ) × ℝ => step y q.2) :=
      measurable_step.comp (measurable_const.prodMk measurable_snd)
    exact (a.sub c).mul (b.sub c)
  have hint : Integrable (Function.uncurry fun (p : ℝ × ℝ) (t : ℝ) =>
      (step p.1 t - step y t) * (step p.2 t - step y t)) ((μ.prod μ).prod volume) := by
    refine (integrable_prod_iff meas.aestronglyMeasurable).mpr ⟨ae_of_all _ fun p => ?_, ?_⟩
    · refine (integrable_sq p.1 y).mono' ?_ (ae_of_all _ fun t => abs_gap_mul_le p.1 p.2 y t)
      exact (meas.comp (measurable_const.prodMk measurable_id)).aestronglyMeasurable
    · refine i1.mono' meas.aestronglyMeasurable.norm.integral_prod_right' (ae_of_all _ fun p => ?_)
      rw [Real.norm_of_nonneg (integral_nonneg fun t => norm_nonneg _)]
      exact (integral_mono_of_nonneg (ae_of_all _ fun t => norm_nonneg _) (integrable_sq p.1 y)
        (ae_of_all _ fun t => abs_gap_mul_le p.1 p.2 y t)).trans_eq (one_value _ _)
  simp_rw [h2]
  rw [← integral_integral_swap hint]
  simp_rw [integral_gap_mul]
  have i12 : Integrable (fun p : ℝ × ℝ => |p.1 - y| + |p.2 - y|) (μ.prod μ) := i1.add i2
  rw [integral_const_mul, integral_sub i12 i3, integral_add i1 i2]
  have e1 : ∫ p : ℝ × ℝ, |p.1 - y| ∂(μ.prod μ) = ∫ x, |x - y| ∂μ := by
    simpa using integral_prod_mul (μ := μ) (ν := μ) (fun x => |x - y|) (fun _ => (1 : ℝ))
  have e2 : ∫ p : ℝ × ℝ, |p.2 - y| ∂(μ.prod μ) = ∫ x, |x - y| ∂μ := by
    simpa using integral_prod_mul (μ := μ) (ν := μ) (fun _ => (1 : ℝ)) (fun x => |x - y|)
  rw [e1, e2]; ring

/-- The CRPS never exceeds the mean distance between the forecast draws and the measurement. -/
theorem crps_le_mean_distance (μ : Measure ℝ) [IsProbabilityMeasure μ]
    (hμ : Integrable (fun x => x) μ) (y : ℝ) :
    ∫ t, (F μ t - step y t) ^ 2 ≤ ∫ x, |x - y| ∂μ := by
  rw [crps_of_law μ hμ y]
  have : 0 ≤ ∫ p, |p.1 - p.2| ∂(μ.prod μ) := integral_nonneg fun _ => abs_nonneg _
  linarith

/-- MAE of centred normal errors of variance `v`. -/
theorem abs_normal (v : ℝ≥0) : ∫ x, |x| ∂(gaussianReal 0 v) = √(2 * v / π) := by
  by_cases hv : v = 0
  · subst hv; simp [gaussianReal_zero_var]
  · have hv' : (0 : ℝ) < v := by exact_mod_cast pos_iff_ne_zero.mpr hv
    have hp := Real.pi_pos
    rw [integral_gaussianReal_eq_integral_smul hv]
    have h : ∀ x : ℝ, gaussianPDFReal 0 v x • |x|
        = (√(2 * π * v))⁻¹ * ((fun u : ℝ => u * rexp (-(2 * (v : ℝ))⁻¹ * u ^ 2)) |x|) := by
      intro x
      have e : -x ^ 2 / (2 * (v : ℝ)) = -(2 * (v : ℝ))⁻¹ * x ^ 2 := by ring
      simp only [gaussianPDFReal, smul_eq_mul, sub_zero, sq_abs, e]; ring
    simp_rw [h]
    rw [integral_const_mul, integral_comp_abs (f := fun u : ℝ => u * rexp (-(2 * (v : ℝ))⁻¹ * u ^ 2))]
    have g : ∫ x in Ioi (0 : ℝ), x * rexp (-(2 * (v : ℝ))⁻¹ * x ^ 2) = v := by
      have k := integral_rpow_mul_exp_neg_mul_rpow (p := 2) (q := 1) (b := (2 * (v : ℝ))⁻¹)
        two_pos (by norm_num) (by positivity)
      have k1 : ∫ x in Ioi (0 : ℝ), x * rexp (-(2 * (v : ℝ))⁻¹ * x ^ 2)
          = ∫ x in Ioi (0 : ℝ), x ^ (1 : ℝ) * rexp (-(2 * (v : ℝ))⁻¹ * x ^ (2 : ℝ)) := by
        refine setIntegral_congr_fun measurableSet_Ioi fun x _ => ?_
        simp only [Real.rpow_one, Real.rpow_two]
      rw [k1, k]
      have k2 : (-((1 : ℝ) + 1) / 2) = -1 := by norm_num
      have k3 : (((1 : ℝ) + 1) / 2) = 1 := by norm_num
      rw [k2, k3, Real.Gamma_one, Real.rpow_neg_one, inv_inv]; ring
    rw [g, show 2 * (v : ℝ) / π = (2 * v) ^ 2 / (2 * π * v) by field_simp,
      Real.sqrt_div (by positivity), Real.sqrt_sq (by positivity)]
    ring

lemma law_of_difference (v w : ℝ≥0) :
    ((gaussianReal 0 v).prod (gaussianReal 0 w)).map (fun p : ℝ × ℝ => p.1 - p.2)
      = gaussianReal 0 (v + w) := by
  have hi : IndepFun (fun p : ℝ × ℝ => p.1) (fun p : ℝ × ℝ => -p.2)
      ((gaussianReal 0 v).prod (gaussianReal 0 w)) :=
    indepFun_prod (X := fun x : ℝ => x) (Y := fun x : ℝ => -x) measurable_id measurable_neg
  have hX : HasLaw (fun p : ℝ × ℝ => p.1) (gaussianReal 0 v)
      ((gaussianReal 0 v).prod (gaussianReal 0 w)) :=
    ⟨measurable_fst.aemeasurable, by simp⟩
  have hY : HasLaw (fun p : ℝ × ℝ => -p.2) (gaussianReal 0 w)
      ((gaussianReal 0 v).prod (gaussianReal 0 w)) :=
    ⟨measurable_snd.neg.aemeasurable, by
      have a := Measure.map_snd_prod (μ := gaussianReal 0 v) (ν := gaussianReal 0 w)
      have b := Measure.map_map (μ := (gaussianReal 0 v).prod (gaussianReal 0 w))
        (measurable_neg (G := ℝ)) measurable_snd
      have c := gaussianReal_map_neg (μ := 0) (v := w)
      rw [a] at b
      simp only [measure_univ, one_smul, neg_zero] at b c
      exact b.symm.trans c⟩
  have := gaussianReal_add_gaussianReal_of_indepFun hi hX hY
  simp only [add_zero] at this
  rw [← this]
  congr 1

/-- Mean distance between two independent centred normal draws. -/
theorem abs_two_normals (v w : ℝ≥0) :
    ∫ p, |p.1 - p.2| ∂((gaussianReal 0 v).prod (gaussianReal 0 w)) = √(2 * (v + w) / π) := by
  have h := integral_map (μ := (gaussianReal 0 v).prod (gaussianReal 0 w))
    (φ := fun p : ℝ × ℝ => p.1 - p.2) (measurable_fst.sub measurable_snd).aemeasurable
    (f := fun z : ℝ => |z|) continuous_abs.aestronglyMeasurable
  rw [← h, law_of_difference, abs_normal]
  push_cast; rfl

lemma integrable_id_normal (v : ℝ≥0) : Integrable (fun x : ℝ => x) (gaussianReal 0 v) :=
  (memLp_id_gaussianReal (μ := 0) (v := v) 1).integrable le_rfl

/-- Mean CRPS: normal errors of variance `w`, normal forecast of variance `v`. -/
theorem mean_crps (v w : ℝ≥0) :
    ∫ y, (∫ t, (F (gaussianReal 0 v) t - step y t) ^ 2) ∂(gaussianReal 0 w)
      = √(2 * (v + w) / π) - 1 / 2 * √(2 * (v + v) / π) := by
  have i3 : Integrable (fun p : ℝ × ℝ => |p.1 - p.2|) ((gaussianReal 0 v).prod (gaussianReal 0 w)) :=
    (((integrable_id_normal v).comp_fst _).sub ((integrable_id_normal w).comp_snd _)).abs
  simp_rw [crps_of_law _ (integrable_id_normal v)]
  rw [integral_sub i3.integral_prod_right (integrable_const _), ← integral_prod_symm _ i3,
    abs_two_normals, abs_two_normals]
  simp

/-- The link: mean CRPS = MAE * (√(1 + r²) - r / √2), with `r` = spread of the forecast / spread of the errors. -/
theorem crps_and_mae (σ r : ℝ≥0) :
    ∫ y, (∫ t, (F (gaussianReal 0 ((r * σ) ^ 2)) t - step y t) ^ 2) ∂(gaussianReal 0 (σ ^ 2))
      = (∫ y, |y| ∂(gaussianReal 0 (σ ^ 2))) * (√(1 + (r : ℝ) ^ 2) - r / √2) := by
  rw [mean_crps, abs_normal]
  push_cast
  have hp := Real.pi_pos
  have hs : (0 : ℝ) ≤ σ := σ.coe_nonneg
  have hr : (0 : ℝ) ≤ r := r.coe_nonneg
  have a : √(2 * (((r : ℝ) * σ) ^ 2 + (σ : ℝ) ^ 2) / π) = √(2 * (σ : ℝ) ^ 2 / π) * √(1 + (r : ℝ) ^ 2) := by
    rw [← Real.sqrt_mul (by positivity)]; congr 1; ring
  have b : √(2 * (((r : ℝ) * σ) ^ 2 + ((r : ℝ) * σ) ^ 2) / π) = √(2 * (σ : ℝ) ^ 2 / π) * (r * √2) := by
    have : (r : ℝ) * √2 = √(2 * (r : ℝ) ^ 2) := by
      rw [Real.sqrt_mul (by norm_num), Real.sqrt_sq hr]; ring
    rw [this, ← Real.sqrt_mul (by positivity)]; congr 1; ring
  rw [a, b]
  have c : (r : ℝ) / √2 = 1 / 2 * (r * √2) := by
    have h2 : √2 * √2 = (2 : ℝ) := Real.mul_self_sqrt (by norm_num)
    have h0 : √2 ≠ (0 : ℝ) := by positivity
    field_simp; nlinarith [h2]
  rw [c]; ring

/-- No margin does better than the right one: the factor is at least 1/√2 (about 0.71). -/
theorem best_margin (r : ℝ) : 1 / √2 ≤ √(1 + r ^ 2) - r / √2 := by
  have h0 : (0 : ℝ) < √2 := by positivity
  have h2 : √2 * √2 = (2 : ℝ) := Real.mul_self_sqrt (by norm_num)
  have h : (1 + r) / √2 ≤ √(1 + r ^ 2) := by
    refine Real.le_sqrt_of_sq_le ?_
    rw [div_pow, Real.sq_sqrt (by norm_num)]
    nlinarith [sq_nonneg (1 - r)]
  have e : (1 + r) / √2 = 1 / √2 + r / √2 := by ring
  linarith

/-- The minimum is reached at the right margin only. -/
theorem best_margin_only (r : ℝ) (hr : 0 ≤ r) : √(1 + r ^ 2) - r / √2 = 1 / √2 ↔ r = 1 := by
  constructor
  · intro h
    have e : √(1 + r ^ 2) = (1 + r) / √2 := by
      have : (1 + r) / √2 = 1 / √2 + r / √2 := by ring
      linarith
    have s : 1 + r ^ 2 = (1 + r) ^ 2 / 2 := by
      have := congrArg (fun z => z ^ 2) e
      simpa [Real.sq_sqrt (by positivity : (0 : ℝ) ≤ 1 + r ^ 2), div_pow] using this
    have : (r - 1) ^ 2 = 0 := by nlinarith
    nlinarith [pow_eq_zero_iff (two_ne_zero) |>.mp this]
  · rintro rfl
    have h2 : √2 * √2 = (2 : ℝ) := Real.mul_self_sqrt (by norm_num)
    have h0 : √2 ≠ (0 : ℝ) := by positivity
    norm_num
    field_simp; nlinarith [h2]

/-- A margin helps as long as it is less than 2√2 (about 2.83) times too wide. -/
theorem margin_helps (r : ℝ) (hr : 0 < r) : √(1 + r ^ 2) - r / √2 < 1 ↔ r < 2 * √2 := by
  have h0 : (0 : ℝ) < √2 := by positivity
  have h2 : √2 * √2 = (2 : ℝ) := Real.mul_self_sqrt (by norm_num)
  have q : r / √2 = r * √2 / 2 := by field_simp; nlinarith [h2]
  have pos : (0 : ℝ) < 1 + r / √2 := by positivity
  have key : √(1 + r ^ 2) - r / √2 < 1 ↔ 1 + r ^ 2 < (1 + r / √2) ^ 2 := by
    rw [← Real.sqrt_lt' pos]; constructor <;> intro h <;> linarith
  rw [key, q]
  constructor
  · intro h; by_contra hc'; have hc := not_lt.mp hc'; nlinarith [mul_pos hr h0, mul_le_mul_of_nonneg_left hc hr.le]
  · intro h; nlinarith [mul_pos hr h0, mul_lt_mul_of_pos_left h hr]

end ProbScoresLaw

/-! ## 3. MAE and RMSE -/

namespace MaeRmse

open Finset

/-- The RMSE is never smaller than the MAE. -/
theorem mae_le_rmse {n : ℕ} (hn : 0 < n) (e : Fin n → ℝ) :
    (∑ i, |e i|) / n ≤ √((∑ i, (e i) ^ 2) / n) := by
  have hn' : (0 : ℝ) < n := by exact_mod_cast hn
  refine Real.le_sqrt_of_sq_le ?_
  have h := sq_sum_le_card_mul_sum_sq (s := univ) (f := fun i => |e i|)
  simp only [card_univ, Fintype.card_fin, sq_abs] at h
  rw [div_pow, div_le_div_iff₀ (by positivity) hn']
  nlinarith [mul_le_mul_of_nonneg_right h hn'.le]

end MaeRmse

/-! ## 4. Two laws, and an uncertain measurement -/

namespace TwoLaws

open MeasureTheory Set

noncomputable def step (a t : ℝ) : ℝ := if a ≤ t then 1 else 0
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

lemma integral_mul4 (a b c d : ℝ) :
    ∫ t, (step a t - step b t) * (step c t - step d t)
      = 1 / 2 * (|a - d| + |c - b| - |a - c| - |b - d|) := by
  have h : ∀ t, (step a t - step b t) * (step c t - step d t)
      = (1 / 2 * (step a t - step d t) ^ 2 + 1 / 2 * (step c t - step b t) ^ 2)
        - (1 / 2 * (step a t - step c t) ^ 2 + 1 / 2 * (step b t - step d t) ^ 2) := fun t => by ring
  have i1 : Integrable (fun t => 1 / 2 * (step a t - step d t) ^ 2 + 1 / 2 * (step c t - step b t) ^ 2) :=
    ((integrable_sq a d).const_mul _).add ((integrable_sq c b).const_mul _)
  have i2 : Integrable (fun t => 1 / 2 * (step a t - step c t) ^ 2 + 1 / 2 * (step b t - step d t) ^ 2) :=
    ((integrable_sq a c).const_mul _).add ((integrable_sq b d).const_mul _)
  simp_rw [h]
  rw [integral_sub i1 i2, integral_add ((integrable_sq a d).const_mul _) ((integrable_sq c b).const_mul _),
    integral_add ((integrable_sq a c).const_mul _) ((integrable_sq b d).const_mul _)]
  simp only [integral_const_mul, one_value]
  ring

lemma abs_mul4_le (a b c d t : ℝ) :
    ‖(step a t - step b t) * (step c t - step d t)‖ ≤ (step a t - step b t) ^ 2 := by
  unfold step
  by_cases h1 : a ≤ t <;> by_cases h2 : b ≤ t <;> by_cases h3 : c ≤ t <;> by_cases h4 : d ≤ t <;>
    simp [h1, h2, h3, h4]

lemma measurable_step : Measurable (fun p : ℝ × ℝ => step p.1 p.2) := by
  unfold step
  exact Measurable.ite (measurableSet_le measurable_fst measurable_snd) measurable_const measurable_const

variable (μ ν : Measure ℝ) [IsProbabilityMeasure μ] [IsProbabilityMeasure ν]

lemma int_step (t : ℝ) : Integrable (fun x => step x t) μ := by
  refine Integrable.of_bound
    (measurable_step.comp (measurable_id.prodMk measurable_const)).aestronglyMeasurable 1
    (ae_of_all _ fun x => ?_)
  show ‖step x t‖ ≤ 1
  unfold step; split_ifs <;> simp

lemma gap_as_mean (t : ℝ) : F μ t - F ν t = ∫ p : ℝ × ℝ, (step p.1 t - step p.2 t) ∂(μ.prod ν) := by
  rw [integral_sub ((int_step μ t).comp_fst ν) ((int_step ν t).comp_snd μ)]
  have e1 : ∫ p : ℝ × ℝ, step p.1 t ∂(μ.prod ν) = F μ t := by
    simpa [F] using integral_prod_mul (μ := μ) (ν := ν) (fun x => step x t) (fun _ => (1 : ℝ))
  have e2 : ∫ p : ℝ × ℝ, step p.2 t ∂(μ.prod ν) = F ν t := by
    simpa [F] using integral_prod_mul (μ := μ) (ν := ν) (fun _ => (1 : ℝ)) (fun x => step x t)
  rw [e1, e2]

/-- Two laws with a finite mean: area of the squared gap. -/
theorem two_laws (hμ : Integrable (fun x => x) μ) (hν : Integrable (fun x => x) ν) :
    ∫ t, (F μ t - F ν t) ^ 2
      = ∫ p, |p.1 - p.2| ∂(μ.prod ν) - 1 / 2 * ∫ p, |p.1 - p.2| ∂(μ.prod μ)
        - 1 / 2 * ∫ p, |p.1 - p.2| ∂(ν.prod ν) := by
  set π := μ.prod ν with hπ
  have h2 : ∀ t, (F μ t - F ν t) ^ 2
      = ∫ q : (ℝ × ℝ) × (ℝ × ℝ), (step q.1.1 t - step q.1.2 t) * (step q.2.1 t - step q.2.2 t) ∂(π.prod π) := by
    intro t
    rw [integral_prod_mul (fun p : ℝ × ℝ => step p.1 t - step p.2 t) (fun p : ℝ × ℝ => step p.1 t - step p.2 t),
      ← gap_as_mean, sq]
  have x1 : Integrable (fun p : ℝ × ℝ => p.1) π := hμ.comp_fst ν
  have x2 : Integrable (fun p : ℝ × ℝ => p.2) π := hν.comp_snd μ
  have a1 : Integrable (fun q : (ℝ × ℝ) × (ℝ × ℝ) => q.1.1) (π.prod π) := x1.comp_fst π
  have a2 : Integrable (fun q : (ℝ × ℝ) × (ℝ × ℝ) => q.1.2) (π.prod π) := x2.comp_fst π
  have a3 : Integrable (fun q : (ℝ × ℝ) × (ℝ × ℝ) => q.2.1) (π.prod π) := x1.comp_snd π
  have a4 : Integrable (fun q : (ℝ × ℝ) × (ℝ × ℝ) => q.2.2) (π.prod π) := x2.comp_snd π
  have i12 : Integrable (fun q : (ℝ × ℝ) × (ℝ × ℝ) => |q.1.1 - q.1.2|) (π.prod π) := (a1.sub a2).abs
  have i14 : Integrable (fun q : (ℝ × ℝ) × (ℝ × ℝ) => |q.1.1 - q.2.2|) (π.prod π) := (a1.sub a4).abs
  have i32 : Integrable (fun q : (ℝ × ℝ) × (ℝ × ℝ) => |q.2.1 - q.1.2|) (π.prod π) := (a3.sub a2).abs
  have i13 : Integrable (fun q : (ℝ × ℝ) × (ℝ × ℝ) => |q.1.1 - q.2.1|) (π.prod π) := (a1.sub a3).abs
  have i24 : Integrable (fun q : (ℝ × ℝ) × (ℝ × ℝ) => |q.1.2 - q.2.2|) (π.prod π) := (a2.sub a4).abs
  have st : ∀ g : ((ℝ × ℝ) × (ℝ × ℝ)) × ℝ → ℝ, Measurable g → Measurable (fun z => step (g z) z.2) :=
    fun g hg => measurable_step.comp (hg.prodMk measurable_snd)
  have meas : Measurable (fun z : ((ℝ × ℝ) × (ℝ × ℝ)) × ℝ =>
      (step z.1.1.1 z.2 - step z.1.1.2 z.2) * (step z.1.2.1 z.2 - step z.1.2.2 z.2)) :=
    ((st (fun z => z.1.1.1) (by fun_prop)).sub (st (fun z => z.1.1.2) (by fun_prop))).mul
      ((st (fun z => z.1.2.1) (by fun_prop)).sub (st (fun z => z.1.2.2) (by fun_prop)))
  have hint : Integrable (Function.uncurry fun (q : (ℝ × ℝ) × (ℝ × ℝ)) (t : ℝ) =>
      (step q.1.1 t - step q.1.2 t) * (step q.2.1 t - step q.2.2 t)) ((π.prod π).prod volume) := by
    refine (integrable_prod_iff meas.aestronglyMeasurable).mpr ⟨ae_of_all _ fun q => ?_, ?_⟩
    · refine (integrable_sq q.1.1 q.1.2).mono' ?_ (ae_of_all _ fun t => abs_mul4_le _ _ _ _ t)
      exact (meas.comp (measurable_const.prodMk measurable_id)).aestronglyMeasurable
    · refine i12.mono' meas.aestronglyMeasurable.norm.integral_prod_right' (ae_of_all _ fun q => ?_)
      rw [Real.norm_of_nonneg (integral_nonneg fun t => norm_nonneg _)]
      exact (integral_mono_of_nonneg (ae_of_all _ fun t => norm_nonneg _) (integrable_sq q.1.1 q.1.2)
        (ae_of_all _ fun t => abs_mul4_le _ _ _ _ t)).trans_eq (one_value _ _)
  have j1 : Integrable (fun q : (ℝ × ℝ) × (ℝ × ℝ) => |q.1.1 - q.2.2| + |q.2.1 - q.1.2|) (π.prod π) := i14.add i32
  have j2 : Integrable (fun q : (ℝ × ℝ) × (ℝ × ℝ) => |q.1.1 - q.2.2| + |q.2.1 - q.1.2| - |q.1.1 - q.2.1|) (π.prod π) :=
    j1.sub i13
  -- laws of the four pairs of coordinates
  have m1 : π.map Prod.fst = μ := by simp [hπ]
  have m2 : π.map Prod.snd = ν := by simp [hπ]
  have pair : ∀ (f g : ℝ × ℝ → ℝ) (α β : Measure ℝ), Measurable f → Measurable g → π.map f = α → π.map g = β →
      ∫ q : (ℝ × ℝ) × (ℝ × ℝ), |f q.1 - g q.2| ∂(π.prod π) = ∫ p, |p.1 - p.2| ∂(α.prod β) := by
    intro f g α β hf hg ha hb
    rw [← ha, ← hb, Measure.map_prod_map _ _ hf hg,
      integral_map (hf.prodMap hg).aemeasurable (by fun_prop)]
    rfl
  have e14 : ∫ q : (ℝ × ℝ) × (ℝ × ℝ), |q.1.1 - q.2.2| ∂(π.prod π) = ∫ p, |p.1 - p.2| ∂(μ.prod ν) :=
    pair _ _ _ _ measurable_fst measurable_snd m1 m2
  have e13 : ∫ q : (ℝ × ℝ) × (ℝ × ℝ), |q.1.1 - q.2.1| ∂(π.prod π) = ∫ p, |p.1 - p.2| ∂(μ.prod μ) :=
    pair _ _ _ _ measurable_fst measurable_fst m1 m1
  have e24 : ∫ q : (ℝ × ℝ) × (ℝ × ℝ), |q.1.2 - q.2.2| ∂(π.prod π) = ∫ p, |p.1 - p.2| ∂(ν.prod ν) :=
    pair _ _ _ _ measurable_snd measurable_snd m2 m2
  have e32 : ∫ q : (ℝ × ℝ) × (ℝ × ℝ), |q.2.1 - q.1.2| ∂(π.prod π) = ∫ p, |p.1 - p.2| ∂(μ.prod ν) := by
    rw [← e14, ← integral_prod_swap]; rfl
  simp_rw [h2]
  rw [← integral_integral_swap hint]
  simp_rw [integral_mul4]
  rw [integral_const_mul, integral_sub j2 i24, integral_sub j1 i13, integral_add i14 i32, e14, e13, e24, e32]
  ring

/-! ## The same area, read as a mean CRPS -/

/-- CRPS of the law `μ` for the observed value `y`. -/
noncomputable def crps (μ : Measure ℝ) (y : ℝ) : ℝ := ∫ t, (F μ t - step y t) ^ 2

lemma F_dirac (y t : ℝ) : F (Measure.dirac y) t = step y t := by
  unfold F
  exact integral_dirac (fun x => step x t) y

lemma crps_eq (hμ : Integrable (fun x => x) μ) (y : ℝ) :
    crps μ y = ∫ x, |x - y| ∂μ - 1 / 2 * ∫ p, |p.1 - p.2| ∂(μ.prod μ) := by
  have hd : Integrable (fun x : ℝ => x) (Measure.dirac y) := by
    exact integrable_dirac (by simp)
  have h := two_laws μ (Measure.dirac y) hμ hd
  have e1 : ∫ p : ℝ × ℝ, |p.1 - p.2| ∂(μ.prod (Measure.dirac y)) = ∫ x, |x - y| ∂μ := by
    rw [Measure.prod_dirac, integral_map (by fun_prop) (by fun_prop)]
  have e2 : ∫ p : ℝ × ℝ, |p.1 - p.2| ∂((Measure.dirac y).prod (Measure.dirac y)) = 0 := by
    rw [Measure.dirac_prod_dirac, integral_dirac]
    simp
  rw [e1, e2] at h
  simp only [F_dirac] at h
  unfold crps
  rw [h]
  ring

/-- If the observations follow `ν`, forecasting `μ` instead of `ν` costs, on average, the area of the squared gap. -/
theorem mean_excess (hμ : Integrable (fun x => x) μ) (hν : Integrable (fun x => x) ν) :
    ∫ y, crps μ y ∂ν - ∫ y, crps ν y ∂ν = ∫ t, (F μ t - F ν t) ^ 2 := by
  have mean : ∀ (α : Measure ℝ) [IsProbabilityMeasure α], Integrable (fun x => x) α →
      ∫ y, crps α y ∂ν = ∫ p, |p.1 - p.2| ∂(α.prod ν) - 1 / 2 * ∫ p, |p.1 - p.2| ∂(α.prod α) := by
    intro α _ hα
    have hi : Integrable (fun p : ℝ × ℝ => |p.1 - p.2|) (α.prod ν) :=
      ((hα.comp_fst ν).sub (hν.comp_snd α)).abs
    simp_rw [crps_eq α hα]
    rw [integral_sub hi.integral_prod_right (integrable_const _), integral_prod_symm _ hi]
    simp
  rw [mean μ hμ, mean ν hν, two_laws μ ν hμ hν]
  ring

/-- No forecast beats the true law on average. -/
theorem true_law_is_best (hμ : Integrable (fun x => x) μ) (hν : Integrable (fun x => x) ν) :
    ∫ y, crps ν y ∂ν ≤ ∫ y, crps μ y ∂ν := by
  have h := mean_excess μ ν hμ hν
  have h0 : 0 ≤ ∫ t, (F μ t - F ν t) ^ 2 := integral_nonneg fun t => sq_nonneg _
  linarith

/-! ## An uncertain measurement
The sensor reads `y = T + e`: `P` is the law of the true value `T`, `N` the law of the sensor error `e`,
independent of the forecast. `widen P N` is the law of `T + e`. -/

/-- Law of the sum of two independent draws: a forecast widened by the sensor error. -/
noncomputable def widen (P N : Measure ℝ) : Measure ℝ := (P.prod N).map (fun p => p.1 + p.2)

instance (P N : Measure ℝ) [IsProbabilityMeasure P] [IsProbabilityMeasure N] :
    IsProbabilityMeasure (widen P N) :=
  by unfold widen; infer_instance

lemma integrable_widen (P N : Measure ℝ) [IsProbabilityMeasure P] [IsProbabilityMeasure N]
    (hP : Integrable (fun x => x) P) (hN : Integrable (fun x => x) N) :
    Integrable (fun x => x) (widen P N) := by
  unfold widen
  rw [integrable_map_measure (by fun_prop) (by fun_prop)]
  exact (hP.comp_fst N).add (hN.comp_snd P)

/-- The right method: widen the forecast by the sensor error, then use the usual CRPS.
The true law then gets the best mean score. -/
theorem widened_truth_is_best (P N A : Measure ℝ) [IsProbabilityMeasure P] [IsProbabilityMeasure N]
    [IsProbabilityMeasure A] (hP : Integrable (fun x => x) P) (hN : Integrable (fun x => x) N)
    (hA : Integrable (fun x => x) A) :
    ∫ y, crps (widen P N) y ∂(widen P N) ≤ ∫ y, crps (widen A N) y ∂(widen P N) :=
  true_law_is_best (widen A N) (widen P N) (integrable_widen A N hA hN) (integrable_widen P N hP hN)

/-- For two bell curves the squared spreads add. -/
theorem widen_normal (a b : ℝ) (v w : NNReal) :
    widen (ProbabilityTheory.gaussianReal a v) (ProbabilityTheory.gaussianReal b w)
      = ProbabilityTheory.gaussianReal (a + b) (v + w) := by
  have h := ProbabilityTheory.gaussianReal_conv_gaussianReal (m₁ := a) (m₂ := b) (v₁ := v) (v₂ := w)
  simpa [widen, Measure.conv] using h

/-- Law of the possible true values drawn around the reading `y`. -/
noncomputable def around (N : Measure ℝ) (y : ℝ) : Measure ℝ := N.map (fun e => y + e)

instance (N : Measure ℝ) [IsProbabilityMeasure N] (y : ℝ) : IsProbabilityMeasure (around N y) :=
  by unfold around; infer_instance

lemma integrable_around (N : Measure ℝ) [IsProbabilityMeasure N] (hN : Integrable (fun x => x) N) (y : ℝ) :
    Integrable (fun x => x) (around N y) := by
  unfold around
  rw [integrable_map_measure (by fun_prop) (by fun_prop)]
  exact (integrable_const y).add hN

lemma pairs_around (N : Measure ℝ) [IsProbabilityMeasure N] (y : ℝ) :
    ∫ p, |p.1 - p.2| ∂((around N y).prod (around N y)) = ∫ p, |p.1 - p.2| ∂(N.prod N) := by
  unfold around
  rw [Measure.map_prod_map _ _ (by fun_prop) (by fun_prop),
    integral_map (by fun_prop) (by fun_prop)]
  simp [Prod.map]

lemma dist_around (A N : Measure ℝ) [IsProbabilityMeasure A] [IsProbabilityMeasure N] (y : ℝ) :
    ∫ p, |p.1 - p.2| ∂(A.prod (around N y)) = ∫ p : ℝ × ℝ, |p.1 - (y + p.2)| ∂(A.prod N) := by
  have h : A.prod (around N y) = (A.prod N).map (fun p => (p.1, y + p.2)) := by
    unfold around
    have := Measure.map_prod_map A N (measurable_id (α := ℝ)) (by fun_prop : Measurable (fun e : ℝ => y + e))
    rw [Measure.map_id] at this
    exact this
  rw [h, integral_map (by fun_prop) (by fun_prop)]

/-- The trap: averaged over the readings, the area between the forecast and a curve put on the reading
is the mean CRPS against readings that carry the sensor error twice, up to a constant of the sensor. -/
theorem area_counts_twice (A Q N : Measure ℝ) [IsProbabilityMeasure A] [IsProbabilityMeasure Q]
    [IsProbabilityMeasure N] (hA : Integrable (fun x => x) A) (hQ : Integrable (fun x => x) Q)
    (hN : Integrable (fun x => x) N) :
    ∫ y, (∫ t, (F A t - F (around N y) t) ^ 2) ∂Q
      = ∫ y, crps A y ∂(widen Q N) - 1 / 2 * ∫ p, |p.1 - p.2| ∂(N.prod N) := by
  have h3 : Integrable (fun q : ℝ × (ℝ × ℝ) => |q.2.1 - (q.1 + q.2.2)|) (Q.prod (A.prod N)) := by
    have i1 : Integrable (fun q : ℝ × (ℝ × ℝ) => q.2.1) (Q.prod (A.prod N)) := (hA.comp_fst N).comp_snd Q
    have i2 : Integrable (fun q : ℝ × (ℝ × ℝ) => q.1) (Q.prod (A.prod N)) := hQ.comp_fst (A.prod N)
    have i3 : Integrable (fun q : ℝ × (ℝ × ℝ) => q.2.2) (Q.prod (A.prod N)) := (hN.comp_snd A).comp_snd Q
    exact (i1.sub (i2.add i3)).abs
  have hw := integrable_widen Q N hQ hN
  have key : ∫ y, (∫ p : ℝ × ℝ, |p.1 - (y + p.2)| ∂(A.prod N)) ∂Q = ∫ p, |p.1 - p.2| ∂(A.prod (widen Q N)) := by
    have e : A.prod (widen Q N) = (A.prod (Q.prod N)).map (fun r => (r.1, r.2.1 + r.2.2)) := by
      unfold widen
      have := Measure.map_prod_map A (Q.prod N) (measurable_id (α := ℝ))
        (by fun_prop : Measurable (fun p : ℝ × ℝ => p.1 + p.2))
      rw [Measure.map_id] at this
      exact this
    have hA3 : Integrable (fun r : ℝ × (ℝ × ℝ) => |r.1 - (r.2.1 + r.2.2)|) (A.prod (Q.prod N)) := by
      have i1 : Integrable (fun r : ℝ × (ℝ × ℝ) => r.1) (A.prod (Q.prod N)) := hA.comp_fst (Q.prod N)
      have i2 : Integrable (fun r : ℝ × (ℝ × ℝ) => r.2.1) (A.prod (Q.prod N)) := (hQ.comp_fst N).comp_snd A
      have i3 : Integrable (fun r : ℝ × (ℝ × ℝ) => r.2.2) (A.prod (Q.prod N)) := (hN.comp_snd Q).comp_snd A
      exact (i1.sub (i2.add i3)).abs
    rw [e, integral_map (by fun_prop) (by fun_prop), integral_prod_symm _ hA3]
    have hs : Integrable (fun z : ℝ × ℝ => ∫ x, |x - (z.1 + z.2)| ∂A) (Q.prod N) := hA3.integral_prod_right
    rw [integral_prod _ hs]
    refine integral_congr_ae ?_
    filter_upwards [h3.prod_right_ae] with y hy
    exact integral_prod_symm _ hy
  have hpt : ∀ y, ∫ t, (F A t - F (around N y) t) ^ 2
      = ∫ p : ℝ × ℝ, |p.1 - (y + p.2)| ∂(A.prod N)
        - (1 / 2 * ∫ p, |p.1 - p.2| ∂(A.prod A) + 1 / 2 * ∫ p, |p.1 - p.2| ∂(N.prod N)) := by
    intro y
    rw [two_laws A (around N y) hA (integrable_around N hN y), dist_around, pairs_around]
    ring
  have hmean : ∫ y, crps A y ∂(widen Q N)
      = ∫ p, |p.1 - p.2| ∂(A.prod (widen Q N)) - 1 / 2 * ∫ p, |p.1 - p.2| ∂(A.prod A) := by
    have hi : Integrable (fun p : ℝ × ℝ => |p.1 - p.2|) (A.prod (widen Q N)) :=
      ((hA.comp_fst (widen Q N)).sub (hw.comp_snd A)).abs
    simp_rw [crps_eq A hA]
    rw [integral_sub hi.integral_prod_right (integrable_const _), integral_prod_symm _ hi]
    simp
  simp_rw [hpt]
  rw [integral_sub h3.integral_prod_left (integrable_const _), key, hmean]
  simp
  ring

/-- So the area is lowest, on average, for the law that carries the sensor error once more: too wide. -/
theorem area_prefers_too_wide (A Q N : Measure ℝ) [IsProbabilityMeasure A] [IsProbabilityMeasure Q]
    [IsProbabilityMeasure N] (hA : Integrable (fun x => x) A) (hQ : Integrable (fun x => x) Q)
    (hN : Integrable (fun x => x) N) :
    ∫ y, (∫ t, (F (widen Q N) t - F (around N y) t) ^ 2) ∂Q
      ≤ ∫ y, (∫ t, (F A t - F (around N y) t) ^ 2) ∂Q := by
  have hw := integrable_widen Q N hQ hN
  rw [area_counts_twice A Q N hA hQ hN, area_counts_twice (widen Q N) Q N hw hQ hN]
  have := true_law_is_best A (widen Q N) hA hw
  linarith

end TwoLaws

#print axioms ProbScores.crps_of_one_value
#print axioms ProbScores.squared_gap
#print axioms ProbScores.two_forecasts
#print axioms ProbScores.crps_of_values
#print axioms ProbScores.plain_gap
#print axioms ProbScores.median_only
#print axioms ProbScores.equal_quantiles
#print axioms ProbScores.crps_from_quantiles
#print axioms ProbScores.what_remains
#print axioms ProbScores.honest_is_best
#print axioms ProbScores.qq_line
#print axioms ProbScores.shuffled_hours
#print axioms ProbScoresLaw.one_value
#print axioms ProbScoresLaw.crps_of_law
#print axioms ProbScoresLaw.crps_le_mean_distance
#print axioms ProbScoresLaw.abs_normal
#print axioms ProbScoresLaw.abs_two_normals
#print axioms ProbScoresLaw.mean_crps
#print axioms ProbScoresLaw.crps_and_mae
#print axioms ProbScoresLaw.best_margin
#print axioms ProbScoresLaw.best_margin_only
#print axioms ProbScoresLaw.margin_helps
#print axioms MaeRmse.mae_le_rmse
#print axioms TwoLaws.two_laws
#print axioms TwoLaws.mean_excess
#print axioms TwoLaws.true_law_is_best
#print axioms TwoLaws.widened_truth_is_best
#print axioms TwoLaws.widen_normal
#print axioms TwoLaws.area_counts_twice
#print axioms TwoLaws.area_prefers_too_wide
