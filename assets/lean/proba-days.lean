import Mathlib
/-! From the MAE to the CRPS: the statements of the page "How do you score a probabilistic forecast?"
www.cyrilvoyant.com/tools/probabilistic-forecast-metrics/

1. The CRPS as an area, and its exact formula for a bell-shaped forecast.
2. The ten days of the page: MAE 40, RMSE 50, with and without unit, and how many readings each band holds.
3. The links: with no uncertainty the mean CRPS is the MAE; for bell-shaped errors, MAE = √(2/π) × RMSE and,
   with the right uncertainty, mean CRPS = √(1/π) × RMSE. -/

namespace BellScore

open MeasureTheory Set Real ProbabilityTheory Filter Topology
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

/-! ### The bell curve -/

/-- height of the bell (centre 0, spread 1) -/
noncomputable def φ (z : ℝ) : ℝ := (√(2 * π))⁻¹ * rexp (-z ^ 2 / 2)

/-- cumulative curve of the bell (centre 0, spread 1) -/
noncomputable def Φ (z : ℝ) : ℝ := (gaussianReal 0 1).real (Iic z)

lemma pdf_eq (z : ℝ) : gaussianPDFReal 0 1 z = φ z := by
  simp [φ, gaussianPDFReal]

lemma φ_neg (z : ℝ) : φ (-z) = φ z := by
  unfold φ; rw [neg_sq]

lemma int_φ : Integrable φ :=
  (integrable_gaussianPDFReal 0 1).congr (ae_of_all _ pdf_eq)

lemma total : ∫ z, φ z = 1 :=
  (integral_congr_ae (ae_of_all _ fun z => (pdf_eq z).symm)).trans
    (integral_gaussianPDFReal_eq_one 0 one_ne_zero)

lemma mass_low (a : ℝ) : ∫ z in Iic a, φ z = Φ a := by
  have h := gaussianReal_apply_eq_integral (0 : ℝ) (one_ne_zero : (1 : ℝ≥0) ≠ 0) (Iic a)
  have hn : 0 ≤ ∫ z in Iic a, gaussianPDFReal 0 1 z :=
    integral_nonneg fun z => gaussianPDFReal_nonneg _ _ _
  rw [Φ, measureReal_def, h, ENNReal.toReal_ofReal hn]
  exact setIntegral_congr_fun measurableSet_Iic fun z _ => (pdf_eq z).symm

lemma mass_up (a : ℝ) : ∫ z in Ioi a, φ z = 1 - Φ a := by
  have h := intervalIntegral.integral_Iic_add_Ioi (b := a) (f := φ) (μ := volume)
    int_φ.integrableOn int_φ.integrableOn
  rw [mass_low, total] at h
  linarith

lemma Φ_neg (a : ℝ) : Φ (-a) = 1 - Φ a := by
  have h := integral_comp_neg_Iic (-a) φ
  simp only [φ_neg, neg_neg] at h
  rw [← mass_low, h, mass_up]

lemma slope (z : ℝ) : HasDerivAt (fun x => -φ x) (z * φ z) z := by
  have h1 : HasDerivAt (fun x : ℝ => -x ^ 2 / 2) (-z) z := by
    have h := ((hasDerivAt_pow 2 z).neg).div_const 2
    exact h.congr_deriv (by first | (norm_num; done) | (norm_num; ring))
  have h2 := (h1.exp.const_mul (√(2 * π))⁻¹).neg
  exact h2.congr_deriv (by simp only [φ]; ring)

lemma int_zφ : Integrable (fun z => z * φ z) := by
  have h := (integrable_mul_exp_neg_mul_sq (b := 1 / 2) (by norm_num)).const_mul (√(2 * π))⁻¹
  refine h.congr (ae_of_all _ fun z => ?_)
  have e : -(1 / 2 : ℝ) * z ^ 2 = -z ^ 2 / 2 := by ring
  simp only [φ, e]; ring

lemma φ_top : Tendsto φ atTop (𝓝 0) := by
  have h : Tendsto (fun z : ℝ => -(z ^ 2 / 2)) atTop atBot :=
    tendsto_neg_atTop_atBot.comp ((tendsto_pow_atTop two_ne_zero).atTop_div_const (by norm_num))
  have h2 := (Real.tendsto_exp_atBot.comp h).const_mul (√(2 * π))⁻¹
  rw [mul_zero] at h2
  refine h2.congr fun z => ?_
  simp only [φ, Function.comp_apply, neg_div]

lemma φ_bot : Tendsto φ atBot (𝓝 0) :=
  (φ_top.comp tendsto_neg_atBot_atTop).congr fun z => φ_neg z

lemma upper (a : ℝ) : ∫ z in Ioi a, z * φ z = φ a := by
  have t : Tendsto (fun x => -φ x) atTop (𝓝 0) := by
    have := φ_top.neg; rwa [neg_zero] at this
  rw [integral_Ioi_of_hasDerivAt_of_tendsto' (fun z _ => slope z) int_zφ.integrableOn t]; ring

lemma lower (a : ℝ) : ∫ z in Iic a, z * φ z = -φ a := by
  have t : Tendsto (fun x => -φ x) atBot (𝓝 0) := by
    have := φ_bot.neg; rwa [neg_zero] at this
  rw [integral_Iic_of_hasDerivAt_of_tendsto' (fun z _ => slope z) int_zφ.integrableOn t]; ring

/-- mean distance of a standard normal draw to the value `-δ` -/
theorem mean_abs (δ : ℝ) :
    ∫ z, |z + δ| ∂(gaussianReal 0 1) = δ * (2 * Φ δ - 1) + 2 * φ δ := by
  have e : ∫ z, |z + δ| ∂(gaussianReal 0 1) = ∫ z, φ z * |z + δ| := by
    rw [integral_gaussianReal_eq_integral_smul one_ne_zero]
    exact integral_congr_ae (ae_of_all _ fun z => by simp only [smul_eq_mul, pdf_eq])
  have i1 : Integrable (fun z => z * φ z + δ * φ z) := int_zφ.add (int_φ.const_mul δ)
  have hi : Integrable (fun z => φ z * |z + δ|) := by
    refine i1.abs.congr (ae_of_all _ fun z => ?_)
    have hp : 0 ≤ φ z := by unfold φ; positivity
    have q : z * φ z + δ * φ z = φ z * (z + δ) := by ring
    simp only [q, abs_mul, abs_of_nonneg hp]
  have L : ∫ z in Iic (-δ), φ z * |z + δ| = φ δ - δ * (1 - Φ δ) := by
    have c : ∫ z in Iic (-δ), φ z * |z + δ| = ∫ z in Iic (-δ), (-(z * φ z) - δ * φ z) := by
      refine setIntegral_congr_fun measurableSet_Iic fun z hz => ?_
      have hz' : z + δ ≤ 0 := by have := mem_Iic.mp hz; linarith
      simp only [abs_of_nonpos hz']; ring
    have h1 : IntegrableOn (fun z => -(z * φ z)) (Iic (-δ)) := int_zφ.neg.integrableOn
    have h2 : IntegrableOn (fun z => δ * φ z) (Iic (-δ)) := (int_φ.const_mul δ).integrableOn
    rw [c, integral_sub h1 h2, integral_neg, lower, integral_const_mul, mass_low, φ_neg, Φ_neg]
    ring
  have U : ∫ z in Ioi (-δ), φ z * |z + δ| = φ δ + δ * Φ δ := by
    have c : ∫ z in Ioi (-δ), φ z * |z + δ| = ∫ z in Ioi (-δ), (z * φ z + δ * φ z) := by
      refine setIntegral_congr_fun measurableSet_Ioi fun z hz => ?_
      have hz' : 0 ≤ z + δ := by have := mem_Ioi.mp hz; linarith
      simp only [abs_of_nonneg hz']; ring
    have h1 : IntegrableOn (fun z => z * φ z) (Ioi (-δ)) := int_zφ.integrableOn
    have h2 : IntegrableOn (fun z => δ * φ z) (Ioi (-δ)) := (int_φ.const_mul δ).integrableOn
    rw [c, integral_add h1 h2, upper, integral_const_mul, mass_up, φ_neg, Φ_neg]
    ring
  rw [e, ← intervalIntegral.integral_Iic_add_Ioi (b := -δ) hi.integrableOn hi.integrableOn, L, U]
  ring

lemma scaled (σ : ℝ≥0) :
    (gaussianReal 0 1).map (fun z => (σ : ℝ) * z) = gaussianReal 0 (σ ^ 2) := by
  have h := gaussianReal_map_const_mul (μ := 0) (v := 1) (σ : ℝ)
  rw [mul_zero, mul_one] at h
  refine h.trans ?_
  congr 1

/-- mean distance between a bell-shaped forecast (centre 0, spread σ) and a value -/
theorem mean_distance (σ : ℝ≥0) (hσ : 0 < σ) (y : ℝ) :
    ∫ x, |x - y| ∂(gaussianReal 0 (σ ^ 2)) = y * (2 * Φ (y / σ) - 1) + 2 * σ * φ (y / σ) := by
  have hs : (0 : ℝ) < σ := by exact_mod_cast hσ
  have hy : (σ : ℝ) * (y / σ) = y := by field_simp
  have ms : AEStronglyMeasurable (fun x : ℝ => |x - y|) ((gaussianReal 0 1).map (fun z => (σ : ℝ) * z)) :=
    (by fun_prop : Continuous fun x : ℝ => |x - y|).aestronglyMeasurable
  rw [← scaled, integral_map (measurable_const_mul (σ : ℝ)).aemeasurable ms]
  have e : ∀ z : ℝ, |(σ : ℝ) * z - y| = σ * |z + -(y / σ)| := by
    intro z
    have q : (σ : ℝ) * z - y = σ * (z + -(y / σ)) := by rw [mul_add, mul_neg, hy]; ring
    rw [q, abs_mul, abs_of_pos hs]
  simp only [e]
  rw [integral_const_mul, mean_abs, Φ_neg, φ_neg]
  linear_combination (2 * Φ (y / σ) - 1) * hy

lemma F_shift (m : ℝ) (v : ℝ≥0) (t : ℝ) :
    F (gaussianReal m v) t = F (gaussianReal 0 v) (t - m) := by
  have h := gaussianReal_map_const_add (μ := 0) (v := v) m
  rw [zero_add] at h
  have m0 : Measurable (fun x : ℝ => step x t) := measurable_step.comp (measurable_id.prodMk measurable_const)
  unfold F
  rw [← h, integral_map (measurable_const_add m).aemeasurable m0.aestronglyMeasurable]
  refine integral_congr_ae (ae_of_all _ fun x => ?_)
  show step (m + x) t = step x (t - m)
  unfold step
  exact if_congr (by constructor <;> intro h <;> linarith) rfl rfl

/-- The calculation behind every number of the page. Forecast: bell curve, centre `m`, spread `σ`. Reading: `y`. -/
theorem crps_bell (m y : ℝ) (σ : ℝ≥0) (hσ : 0 < σ) :
    ∫ t, (F (gaussianReal m (σ ^ 2)) t - step y t) ^ 2
      = (y - m) * (2 * Φ ((y - m) / σ) - 1) + 2 * σ * φ ((y - m) / σ) - σ / √π := by
  have h1 : ∀ t, (F (gaussianReal m (σ ^ 2)) t - step y t) ^ 2
      = (fun s => (F (gaussianReal 0 (σ ^ 2)) s - step (y - m) s) ^ 2) (t - m) := by
    intro t
    have q : step y t = step (y - m) (t - m) := by
      unfold step
      exact if_congr (by constructor <;> intro h <;> linarith) rfl rfl
    show _ = (F (gaussianReal 0 (σ ^ 2)) (t - m) - step (y - m) (t - m)) ^ 2
    rw [F_shift, q]
  have hs : (0 : ℝ) ≤ σ := σ.coe_nonneg
  have h2 : √(2 * (((σ ^ 2 : ℝ≥0) : ℝ) + ((σ ^ 2 : ℝ≥0) : ℝ)) / π) = 2 * σ / √π := by
    push_cast
    rw [show 2 * ((σ : ℝ) ^ 2 + (σ : ℝ) ^ 2) / π = (2 * σ) ^ 2 / π by ring,
      Real.sqrt_div (by positivity), Real.sqrt_sq (by positivity)]
  calc ∫ t, (F (gaussianReal m (σ ^ 2)) t - step y t) ^ 2
      = ∫ t, (fun s => (F (gaussianReal 0 (σ ^ 2)) s - step (y - m) s) ^ 2) (t - m) :=
        integral_congr_ae (ae_of_all _ h1)
    _ = ∫ s, (F (gaussianReal 0 (σ ^ 2)) s - step (y - m) s) ^ 2 :=
        integral_sub_right_eq_self (fun s => (F (gaussianReal 0 (σ ^ 2)) s - step (y - m) s) ^ 2) m
    _ = _ := by
        rw [crps_of_law _ (integrable_id_normal _), mean_distance σ hσ, abs_two_normals, h2]
        ring

/-! ## The ten days of the page (W/m²): the same forecast, 500, and ten readings -/

noncomputable def rd : Fin 10 → ℝ := ![505, 450, 560, 470, 495, 600, 460, 525, 425, 510]

theorem mean_reading : (∑ i, rd i) / 10 = 500 := by
  norm_num [rd, Fin.sum_univ_succ]

theorem ten_mae : (∑ i, |500 - rd i|) / 10 = 40 := by
  norm_num [rd, Fin.sum_univ_succ]

theorem ten_squares : ∑ i, (500 - rd i) ^ 2 = 25000 := by
  norm_num [rd, Fin.sum_univ_succ]

theorem ten_rmse : √((∑ i, (500 - rd i) ^ 2) / 10) = 50 := by
  rw [ten_squares, show (25000 : ℝ) / 10 = 50 ^ 2 by norm_num, Real.sqrt_sq (by norm_num)]

/-- without unit: 0.08 and 0.10 -/
theorem ten_without_unit :
    (∑ i, |500 - rd i|) / 10 / ((∑ i, rd i) / 10) = 0.08 ∧
    √((∑ i, (500 - rd i) ^ 2) / 10) / ((∑ i, rd i) / 10) = 0.1 := by
  rw [ten_mae, ten_rmse, mean_reading]; norm_num

/-- the largest error (day 6): a quarter of the MAE, two fifths of the mean square -/
theorem weight_of_largest :
    |500 - rd 5| / ∑ i, |500 - rd i| = 0.25 ∧ (500 - rd 5) ^ 2 / ∑ i, (500 - rd i) ^ 2 = 0.4 := by
  have a : ∑ i, |500 - rd i| = 400 := by have := ten_mae; linarith
  have b : 500 - rd 5 = -100 := by norm_num [rd]
  rw [a, ten_squares, b]; norm_num

/-- the shifted case: every forecast 50 too high -/
theorem shifted_mae : (∑ i, |550 - rd i|) / 10 = 62 := by
  norm_num [rd, Fin.sum_univ_succ]

theorem shifted_rmse : √((∑ i, (550 - rd i) ^ 2) / 10) = √5000 := by
  congr 1; norm_num [rd, Fin.sum_univ_succ]

/-- number of readings inside a band of half-width `h` around the forecast `m` -/
noncomputable def inside (m h : ℝ) : ℕ := ∑ i, if |m - rd i| ≤ h then 1 else 0

/-- well tuned: half-width 64.1, 8 readings out of 10 -/
theorem inside_tuned (h : ℝ) (a : 60 ≤ h) (b : h < 75) : inside 500 h = 8 := by
  have k : ∀ i : Fin 10, (if |500 - rd i| ≤ h then 1 else 0 : ℕ) = ![1, 1, 1, 1, 1, 0, 1, 1, 0, 1] i := by
    intro i; fin_cases i <;> norm_num [rd] <;> linarith
  unfold inside; rw [Finset.sum_congr rfl fun i _ => k i]; simp [Fin.sum_univ_succ]

/-- too confident: half-width 19.2, 3 readings out of 10 -/
theorem inside_narrow (h : ℝ) (a : 10 ≤ h) (b : h < 25) : inside 500 h = 3 := by
  have k : ∀ i : Fin 10, (if |500 - rd i| ≤ h then 1 else 0 : ℕ) = ![1, 0, 0, 0, 1, 0, 0, 0, 0, 1] i := by
    intro i; fin_cases i <;> norm_num [rd] <;> linarith
  unfold inside; rw [Finset.sum_congr rfl fun i _ => k i]; simp [Fin.sum_univ_succ]

/-- too cautious: half-width 192.2, all ten readings -/
theorem inside_wide (h : ℝ) (a : 100 ≤ h) : inside 500 h = 10 := by
  have k : ∀ i : Fin 10, (if |500 - rd i| ≤ h then 1 else 0 : ℕ) = 1 := by
    intro i; fin_cases i <;> norm_num [rd] <;> linarith
  unfold inside; rw [Finset.sum_congr rfl fun i _ => k i]; simp

/-- shifted: half-width 96.1 around 550, 8 readings out of 10 -/
theorem inside_shifted (h : ℝ) (a : 90 ≤ h) (b : h < 100) : inside 550 h = 8 := by
  have k : ∀ i : Fin 10, (if |550 - rd i| ≤ h then 1 else 0 : ℕ) = ![1, 0, 1, 1, 1, 1, 1, 1, 0, 1] i := by
    intro i; fin_cases i <;> norm_num [rd] <;> linarith
  unfold inside; rw [Finset.sum_congr rfl fun i _ => k i]; simp [Fin.sum_univ_succ]

/-- The order matters: square each height, then measure the area (50, the absolute error);
measuring the area first and squaring it afterwards would give 2500. -/
theorem square_then_area :
    ∫ t, (step 500 t - step 450 t) ^ 2 = 50 ∧ (∫ t, |step 500 t - step 450 t|) ^ 2 = 2500 := by
  have e : ∀ t, |step 500 t - step 450 t| = (step 500 t - step 450 t) ^ 2 := by
    intro t; unfold step
    by_cases h1 : (500 : ℝ) ≤ t <;> by_cases h2 : (450 : ℝ) ≤ t <;> simp [h1, h2]
  simp_rw [e]
  rw [one_value]; norm_num

/-! ## The links between the metrics -/

/-- With no announced uncertainty, the mean CRPS is the MAE, for any forecasts and any readings. -/
theorem no_uncertainty {n : ℕ} (f y : Fin n → ℝ) :
    (∑ i, ∫ t, (step (f i) t - step (y i) t) ^ 2) / n = (∑ i, |f i - y i|) / n := by
  simp only [one_value]

/-- Mean square of centred bell-shaped errors: the variance. Its root is the RMSE. -/
theorem mean_square (v : ℝ≥0) : ∫ x, x ^ 2 ∂(gaussianReal 0 v) = v := by
  rw [← variance_of_integral_eq_zero (X := fun x : ℝ => x) (by fun_prop) (by simp), variance_fun_id_gaussianReal]

/-- Bell-shaped errors: MAE = √(2/π) × RMSE. -/
theorem mae_from_rmse (v : ℝ≥0) :
    ∫ x, |x| ∂(gaussianReal 0 v) = √(2 / π) * √(∫ x, x ^ 2 ∂(gaussianReal 0 v)) := by
  rw [abs_normal, mean_square, ← Real.sqrt_mul (by positivity)]
  congr 1; ring

/-- Mean CRPS: bell-shaped errors of variance `w`, bell-shaped forecast of variance `v`. -/
theorem mean_crps (v w : ℝ≥0) :
    ∫ y, (∫ t, (F (gaussianReal 0 v) t - step y t) ^ 2) ∂(gaussianReal 0 w)
      = √(2 * (v + w) / π) - 1 / 2 * √(2 * (v + v) / π) := by
  have i3 : Integrable (fun p : ℝ × ℝ => |p.1 - p.2|) ((gaussianReal 0 v).prod (gaussianReal 0 w)) :=
    (((integrable_id_normal v).comp_fst _).sub ((integrable_id_normal w).comp_snd _)).abs
  simp_rw [crps_of_law _ (integrable_id_normal v)]
  rw [integral_sub i3.integral_prod_right (integrable_const _), ← integral_prod_symm _ i3,
    abs_two_normals, abs_two_normals]
  simp

/-- Bell-shaped errors, right uncertainty: mean CRPS = √(1/π) × RMSE. -/
theorem crps_from_rmse (v : ℝ≥0) :
    ∫ y, (∫ t, (F (gaussianReal 0 v) t - step y t) ^ 2) ∂(gaussianReal 0 v)
      = √(1 / π) * √(∫ x, x ^ 2 ∂(gaussianReal 0 v)) := by
  have h : √(2 * ((v : ℝ) + v) / π) = 2 * √(1 / π * v) := by
    rw [show 2 * ((v : ℝ) + v) / π = 2 ^ 2 * (1 / π * v) by ring, Real.sqrt_mul (by norm_num),
      Real.sqrt_sq (by norm_num)]
  rw [mean_crps, mean_square, h, ← Real.sqrt_mul (by positivity)]
  ring

/-- The two constants of the page: about 0.80 and 0.56. -/
theorem two_constants :
    (0.797 < √(2 / π) ∧ √(2 / π) < 0.798) ∧ (0.564 < √(1 / π) ∧ √(1 / π) < 0.565) := by
  have a := Real.pi_gt_d6
  have b := Real.pi_lt_d6
  have p := Real.pi_pos
  refine ⟨⟨Real.lt_sqrt_of_sq_lt ?_, (Real.sqrt_lt' (by norm_num)).2 ?_⟩,
    ⟨Real.lt_sqrt_of_sq_lt ?_, (Real.sqrt_lt' (by norm_num)).2 ?_⟩⟩
  · rw [lt_div_iff₀ p]; nlinarith
  · rw [div_lt_iff₀ p]; nlinarith
  · rw [lt_div_iff₀ p]; nlinarith
  · rw [div_lt_iff₀ p]; nlinarith

/-- A forecast that is exactly right still pays for the uncertainty it announced. -/
theorem exact_costs (m : ℝ) (σ : ℝ≥0) (hσ : 0 < σ) :
    ∫ t, (F (gaussianReal m (σ ^ 2)) t - step m t) ^ 2 = σ * (√2 - 1) / √π := by
  have h2 : √2 * √2 = (2 : ℝ) := Real.mul_self_sqrt (by norm_num)
  have h0 : √2 ≠ (0 : ℝ) := by positivity
  have hp : √π ≠ 0 := by positivity
  rw [crps_bell m m σ hσ]
  simp only [sub_self, zero_div, zero_mul, zero_add, φ]
  rw [Real.sqrt_mul (by norm_num)]
  norm_num
  field_simp
  nlinarith [h2]

/-- As soon as the error reaches the announced uncertainty, the warning pays: the CRPS is below the absolute error. -/
theorem warning_pays (m y : ℝ) (σ : ℝ≥0) (hσ : 0 < σ) (h : (σ : ℝ) ≤ |y - m|) :
    ∫ t, (F (gaussianReal m (σ ^ 2)) t - step y t) ^ 2 < |y - m| := by
  have hs : (0 : ℝ) < σ := by exact_mod_cast hσ
  have hp : (0 : ℝ) < √π := by positivity
  rw [crps_bell m y σ hσ]
  set z : ℝ := (y - m) / σ with hz
  have z1 : 1 ≤ z ^ 2 := by
    rw [hz, div_pow, le_div_iff₀ (by positivity), one_mul, ← sq_abs (y - m)]
    exact pow_le_pow_left₀ hs.le h 2
  have p0 : 0 ≤ Φ z := measureReal_nonneg
  have p1 : Φ z ≤ 1 := measureReal_le_one
  have first : (y - m) * (2 * Φ z - 1) ≤ |y - m| := by
    calc (y - m) * (2 * Φ z - 1) ≤ |(y - m) * (2 * Φ z - 1)| := le_abs_self _
      _ = |y - m| * |2 * Φ z - 1| := abs_mul _ _
      _ ≤ |y - m| * 1 := mul_le_mul_of_nonneg_left (abs_le.2 ⟨by linarith, by linarith⟩) (abs_nonneg _)
      _ = |y - m| := mul_one _
  have small : 2 * φ z < 1 / √π := by
    have e1 : rexp (-z ^ 2 / 2) ≤ rexp (-1 / 2) := Real.exp_le_exp.2 (by linarith)
    have e2 : rexp (-1 / 2) ^ 2 < 1 / 2 := by
      rw [← Real.exp_nat_mul, show ((2 : ℕ) : ℝ) * (-1 / 2) = -1 by norm_num, Real.exp_neg, inv_eq_one_div]
      exact one_div_lt_one_div_of_lt (by norm_num) (by linarith [Real.exp_one_gt_d9])
    have e0 : 0 < rexp (-1 / 2) := Real.exp_pos _
    have s0 : (0 : ℝ) < √2 := by positivity
    have s2 : √2 * √2 = (2 : ℝ) := Real.mul_self_sqrt (by norm_num)
    have e3 : √2 * rexp (-1 / 2) < 1 := by
      by_contra hc
      have hc := not_lt.mp hc
      nlinarith [mul_pos s0 e0]
    have e4 : 2 * φ z = √2 * rexp (-z ^ 2 / 2) / √π := by
      unfold φ
      rw [Real.sqrt_mul (by norm_num)]
      field_simp
      nlinarith [s2]
    rw [e4]
    refine (div_lt_div_iff_of_pos_right hp).2 (lt_of_le_of_lt ?_ e3)
    exact mul_le_mul_of_nonneg_left e1 s0.le
  have : 2 * σ * φ z - σ / √π < 0 := by
    have := mul_lt_mul_of_pos_left small hs
    have e : (σ : ℝ) * (1 / √π) = σ / √π := by ring
    rw [e] at this
    linarith
  linarith

end BellScore

#print axioms BellScore.ten_rmse
#print axioms BellScore.no_uncertainty
#print axioms BellScore.mae_from_rmse
#print axioms BellScore.crps_from_rmse
#print axioms BellScore.two_constants
#print axioms BellScore.exact_costs
#print axioms BellScore.warning_pays
