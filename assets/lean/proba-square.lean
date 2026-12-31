import Mathlib
/-! Two outcomes, 100 W/m² apart. The first one comes with frequency f; the forecast announces it with chance p. -/
namespace SquareRewardsHonesty
/-- mean cost with the square: smallest possible value, plus the squared lie -/
theorem cost (f p : ℝ) : f * (1 - p) ^ 2 + (1 - f) * p ^ 2 = f * (1 - f) + (p - f) ^ 2 := by ring
/-- telling the truth is the best forecast -/
theorem truth_is_best (f p : ℝ) : f * (1 - f) ^ 2 + (1 - f) * f ^ 2 ≤ f * (1 - p) ^ 2 + (1 - f) * p ^ 2 := by nlinarith [sq_nonneg (p - f)]
/-- and the only best one -/
theorem only_truth (f p : ℝ) (h : f * (1 - p) ^ 2 + (1 - f) * p ^ 2 = f * (1 - f) ^ 2 + (1 - f) * f ^ 2) : p = f := by
  have : (p - f) ^ 2 = 0 := by nlinarith
  exact sub_eq_zero.mp (pow_eq_zero_iff (two_ne_zero) |>.mp this)
/-- without the square, when f > 1/2, announcing certainty wins and any p < 1 is worse -/
theorem without_square (f p : ℝ) (hf : 1 / 2 < f) (hp : p < 1) : f * (1 - 1) + (1 - f) * 1 < f * (1 - p) + (1 - f) * p := by nlinarith [mul_pos (sub_pos.mpr hf) (sub_pos.mpr hp)]
/-- the numbers of the page: 16, 20, 32, 20 -/
theorem numbers : (100 : ℝ) * (0.8 * (1 - 0.8) ^ 2 + 0.2 * 0.8 ^ 2) = 16 ∧ (100 : ℝ) * (0.8 * (1 - 1) ^ 2 + 0.2 * 1 ^ 2) = 20 ∧ (100 : ℝ) * (0.8 * (1 - 0.8) + 0.2 * 0.8) = 32 ∧ (100 : ℝ) * (0.8 * (1 - 1) + 0.2 * 1) = 20 := by norm_num
end SquareRewardsHonesty
#print axioms SquareRewardsHonesty.truth_is_best
#print axioms SquareRewardsHonesty.only_truth
#print axioms SquareRewardsHonesty.without_square
#print axioms SquareRewardsHonesty.numbers
