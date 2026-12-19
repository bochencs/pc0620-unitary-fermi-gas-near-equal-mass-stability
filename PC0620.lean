import Mathlib.Analysis.Normed.Group.Basic
import Mathlib.Basic.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Tactic.FieldSimp

/-!
Operator estimates for the two-orbital argument and the mass interval.
All scale factors in the transport equations have been divided by the
positive overlap of the two orbitals at the chosen displacement.
-/
namespace ContactForm

section Transport

variable {V : Type*} [NormedAddCommGroup V]

private theorem triangle_subtraction (x y z : V) :
    ‖x - z‖ ≤ ‖x - y‖ + ‖y - z‖ := by
  simpa only [sub_add_sub_cancel] using norm_add_le (x - y) (y - z)

/-- An annihilator anticommutes with the orthogonal creator and
with the other annihilator. Hence it commutes with their product. -/
theorem pass_two (c d f : V →+ V)
    (hd : ∀ u, c (d u) = -d (c u))
    (hf : ∀ u, c (f u) = -f (c u)) (u : V) :
    c (d (f u)) = d (f (c u)) := by
  rw [hd, hf, map_neg, neg_neg]

/-- The second orbital transfers the vacancy estimate of the first
one between the two positions. U and W denote the two products of
a creator and an annihilator. T is the opposite vacancy projection. -/
theorem transfer (x y r : V) (c U W T : V →+ V) {K e : ℝ}
    (hk : 0 ≤ K) (hc : ∀ z, ‖c z‖ ≤ ‖z‖) (ht : ∀ z, ‖T z‖ ≤ ‖z‖)
    (hu : ∀ z, ‖U z‖ ≤ K * ‖z‖) (hcomm : ∀ z, c (U z) = U (c z))
    (hkill : ∀ z, T (c (W z)) = 0)
    (hx : ‖c x‖ ≤ e) (hy : ‖c y - T (c y)‖ ≤ e) (hr : ‖r‖ ≤ e)
    (heq : x - y = U x - W y + r) :
    ‖c y‖ ≤ (K + 3) * e := by
  have hid : T (c x) - T (c y) = T (U (c x)) + T (c r) := by
    rw [← map_sub, ← map_sub, heq, map_add, map_sub, hcomm, map_add, map_sub,
      hkill, sub_zero]
  have hdiff : ‖T (c x) - T (c y)‖ ≤ K * e + e := by
    rw [hid]
    exact (norm_add_le _ _).trans (add_le_add
      ((ht _).trans ((hu _).trans (mul_le_mul_of_nonneg_left hx hk)))
      ((ht _).trans ((hc _).trans hr)))
  have hty : ‖T (c y)‖ ≤ e + (K * e + e) := by
    rw [norm_sub_rev] at hdiff
    have htri := triangle_subtraction (T (c y)) (T (c x)) (0 : V)
    simp only [sub_zero] at htri
    linarith [ht (c x)]
  have hlast := triangle_subtraction (c y) (T (c y)) (0 : V)
  simp only [sub_zero] at hlast
  linarith

/-- Both first-orbital products disappear under the joint vacancy
projection. The input bounds are the local and transferred estimates. -/
theorem joint_vacancy (x y r u w : V) (P T : V →+ V) {e b : ℝ}
    (hp : ∀ z, ‖P z‖ ≤ ‖z‖) (ht : ∀ z, ‖T z‖ ≤ ‖z‖)
    (hpu : P u = 0) (htw : T w = 0)
    (hcomm : ∀ z, P (T z) = T (P z))
    (hx : ‖x - P x‖ ≤ e) (hy : ‖y - T y‖ ≤ e)
    (hx' : ‖x - T x‖ ≤ b) (hy' : ‖y - P y‖ ≤ b)
    (hr : ‖r‖ ≤ e) (heq : x - y = u - w + r) :
    ‖x - y‖ ≤ 3 * e + 2 * b := by
  have hdiff : ‖P (T x) - P (T y)‖ ≤ e := by
    rw [← map_sub, ← map_sub, heq, map_add, map_sub, htw, sub_zero,
      map_add, hcomm u, hpu, map_zero, zero_add]
    exact (hp _).trans ((ht _).trans hr)
  have hleft : ‖x - P (T x)‖ ≤ e + b := by
    apply (triangle_subtraction x (P x) _).trans
    rw [← map_sub]
    exact add_le_add hx ((hp _).trans hx')
  have hright : ‖P (T y) - y‖ ≤ e + b := by
    rw [norm_sub_rev, hcomm]
    apply (triangle_subtraction y (T y) _).trans
    rw [← map_sub]
    exact add_le_add hy ((ht _).trans hy')
  linarith [triangle_subtraction x (P (T x)) y, triangle_subtraction (P (T x)) (P (T y)) y]

end Transport

/-- The two-body kinetic symbol separates into relative and total
momentum, coordinate by coordinate. -/
theorem relative_energy (a b P q : ℝ) (h : a + b = 2) :
    a * (q + b * P / 2) ^ 2 + b * (-q + a * P / 2) ^ 2 =
      2 * q ^ 2 + a * b * P ^ 2 / 2 := by
  have hb : b = 2 - a := by linarith
  rw [hb]
  ring

/-- A single sector-independent imbalance estimate suffices for the
entire reciprocal interval. -/
theorem reciprocal_interval (C : ℝ) (hc : 1 ≤ C) :
    ∃ m₀ : ℝ, 0 < m₀ ∧ m₀ < 1 ∧
      ∀ m E D : ℝ, m₀ ≤ m → m ≤ 1 / m₀ → 0 ≤ E → |D| ≤ C * E →
      E / 2 ≤ E + ((m - 1) / (m + 1)) * D := by
  have hpos : 0 < 2 * C + 1 := by linarith
  have hnum : 0 < 2 * C - 1 := by linarith
  have hm₀ := div_pos hnum hpos
  refine ⟨(2 * C - 1) / (2 * C + 1), hm₀, (div_lt_one hpos).mpr (by linarith), ?_⟩
  intro m E D hlo hhi _he hd
  have hm : 0 < m + 1 := by linarith
  have hl := (div_le_iff₀ hpos).mp hlo
  have hu := (le_div_iff₀ hm₀).mp hhi
  rw [← mul_div_assoc] at hu
  have hu' := (div_le_iff₀ hpos).mp hu
  have hcp : 0 < 2 * C := by linarith
  have ha : |(m - 1) / (m + 1)| ≤ 1 / (2 * C) := by
    rw [abs_div, abs_of_pos hm, div_le_div_iff₀ hm hcp, ← abs_of_pos hcp, ← abs_mul]
    apply abs_le.mpr
    constructor <;> linarith
  have hbound := mul_le_mul ha hd (abs_nonneg _) (div_pos zero_lt_one hcp).le
  rw [← abs_mul] at hbound
  have heq : 1 / (2 * C) * (C * E) = E / 2 := by
    have hn : C ≠ 0 := by linarith
    field_simp
  rw [heq] at hbound
  linarith [(abs_le.mp hbound).1]

#print axioms pass_two
#print axioms transfer
#print axioms joint_vacancy
#print axioms relative_energy
#print axioms reciprocal_interval

end ContactForm
