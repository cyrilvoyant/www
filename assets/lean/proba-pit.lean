import Mathlib
/-! PIT histogram. If the readings really follow the announced forecast, whose cumulative curve `cdf μ` is continuous,
the announced chance of being at or below the reading is spread evenly: every slice gets its share. -/
open MeasureTheory ProbabilityTheory Set Filter Topology
namespace FlatPit

/-- the chance that the PIT is at most `u` is `u` -/
theorem below (μ : Measure ℝ) [IsProbabilityMeasure μ] (hc : Continuous (cdf μ)) {u : ℝ} (h0 : 0 < u) (h1 : u < 1) :
    μ.real {y | cdf μ y ≤ u} = u := by
  obtain ⟨a, ha⟩ : ∃ a, cdf μ a < u := ((tendsto_cdf_atBot μ).eventually_lt_const h0).exists
  obtain ⟨b, hb⟩ : ∃ b, u < cdf μ b := ((tendsto_cdf_atTop μ).eventually_const_lt h1).exists
  have hmono : Monotone (cdf μ) := monotone_cdf μ
  have hab : a ≤ b := by
    by_contra h
    exact absurd (hmono (not_le.mp h).le) (not_le.mpr (ha.trans hb))
  obtain ⟨x, -, hx⟩ := intermediate_value_Icc hab hc.continuousOn ⟨ha.le, hb.le⟩
  set S : Set ℝ := {y | cdf μ y ≤ u} with hS
  have hne : S.Nonempty := ⟨x, hx.le⟩
  have hbd : BddAbove S := ⟨b, fun y hy => by
    by_contra h
    exact absurd (hmono (not_le.mp h).le) (not_le.mpr (lt_of_le_of_lt hy hb))⟩
  have hcl : IsClosed S := isClosed_le hc continuous_const
  have hm : sSup S ∈ S := hcl.csSup_mem hne hbd
  have hI : S = Iic (sSup S) := by
    ext y
    exact ⟨fun hy => le_csSup hbd hy, fun hy => (hmono hy).trans hm⟩
  have hval : cdf μ (sSup S) = u := le_antisymm hm (hx ▸ hmono (le_csSup hbd hx.le))
  rw [hI, ← cdf_eq_real, hval]

/-- a slice between `u` and `v` gets the share `v - u`: one tenth for each of the ten slices -/
theorem slice (μ : Measure ℝ) [IsProbabilityMeasure μ] (hc : Continuous (cdf μ)) {u v : ℝ} (h0 : 0 < u) (huv : u ≤ v) (h1 : v < 1) :
    μ.real {y | u < cdf μ y ∧ cdf μ y ≤ v} = v - u := by
  have hu : MeasurableSet {y | cdf μ y ≤ u} := (isClosed_le hc continuous_const).measurableSet
  have hsub : {y | cdf μ y ≤ u} ⊆ {y | cdf μ y ≤ v} := fun y hy => le_trans hy huv
  have hd : {y | u < cdf μ y ∧ cdf μ y ≤ v} = {y | cdf μ y ≤ v} \ {y | cdf μ y ≤ u} := by
    ext y
    simp only [mem_setOf_eq, mem_diff, not_le]
    exact and_comm
  rw [hd, measureReal_diff hsub hu, below μ hc (h0.trans_le huv) h1, below μ hc h0 (huv.trans_lt h1)]

end FlatPit
#print axioms FlatPit.below
#print axioms FlatPit.slice
