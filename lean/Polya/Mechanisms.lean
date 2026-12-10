import Mathlib.Data.Real.Sqrt
import Mathlib.Algebra.Order.BigOperators.Ring.Finset
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Ring
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity

/-!
# Algebraic certificates for the endpoint investigations

These are intermediate results, not a proof of planar Dirichlet Pólya.
The finite probability theorem below proves the reciprocal remainder formula;
it does not identify a finite distribution with a domain's crossing current.
The angular inequality applies to arbitrary finite real vectors. The Schur and
fermionic identities certify their stated scalar hypotheses only.
-/

namespace Polya.Mechanisms

noncomputable section

open scoped BigOperators

/-- The nonnegative endpoint remainder for a crossing pair `0 < x ≤ 1 ≤ y`. -/
def edgeGap (x y : ℝ) : ℝ :=
  (1 - x) * (y - 1) * (x + y) / (x * y * (x + y - 1))

theorem crossing_denominator_pos {x y : ℝ} (hx : 0 < x) (hy : 1 ≤ y) :
    0 < x + y - 1 := by linarith

/-- Exact refinement of the reciprocal endpoint inequality. -/
theorem reciprocal_edge_identity {x y : ℝ} (hx : 0 < x) (hy : 1 ≤ y) :
    1 / x + 1 / y = 1 + 1 / (x + y - 1) + edgeGap x y := by
  have hy0 : 0 < y := by linarith
  have hz := crossing_denominator_pos hx hy
  unfold edgeGap
  field_simp
  nlinarith [ne_of_gt hx, ne_of_gt hy0, ne_of_gt hz]

theorem edgeGap_nonneg {x y : ℝ} (hx : 0 < x) (hx1 : x ≤ 1) (hy : 1 ≤ y) :
    0 ≤ edgeGap x y := by
  have hy0 : 0 < y := by linarith
  have hz := crossing_denominator_pos hx hy
  unfold edgeGap
  exact div_nonneg
    (mul_nonneg (mul_nonneg (sub_nonneg.mpr hx1) (sub_nonneg.mpr hy))
      (add_pos hx hy0).le)
    (mul_pos (mul_pos hx hy0) hz).le

/-- The exact reciprocal Jensen remainder, before taking expectations. -/
theorem reciprocal_gap_identity {a z : ℝ} (ha : 0 < a) (hz : 0 < z) :
    1 / z = 1 / a - (z - a) / a ^ 2 + (z - a) ^ 2 / (a ^ 2 * z) := by
  field_simp
  nlinarith [ne_of_gt ha, ne_of_gt hz]

/-- Exact finite weighted Jensen identity, with the mean explicitly supplied.
The weights need not be nonnegative for this algebraic identity. -/
theorem finite_reciprocal_gap {ι : Type*} (s : Finset ι) (p z : ι → ℝ) {a : ℝ}
    (ha : 0 < a) (hz : ∀ i ∈ s, 0 < z i)
    (hp : ∑ i ∈ s, p i = 1) (hmean : ∑ i ∈ s, p i * z i = a) :
    (∑ i ∈ s, p i * (1 / z i)) =
      1 / a + (∑ i ∈ s, p i * ((z i - a) ^ 2 / z i)) / a ^ 2 := by
  have hpoint : ∀ i ∈ s, p i * (1 / z i) =
      p i / a - (p i * z i - p i * a) / a ^ 2 +
        (p i * ((z i - a) ^ 2 / z i)) / a ^ 2 := by
    intro i hi
    rw [reciprocal_gap_identity ha (hz i hi)]
    ring
  calc
    _ = ∑ i ∈ s, (p i / a - (p i * z i - p i * a) / a ^ 2 +
        (p i * ((z i - a) ^ 2 / z i)) / a ^ 2) := Finset.sum_congr rfl hpoint
    _ = _ := by
      simp only [Finset.sum_add_distrib, Finset.sum_sub_distrib, div_eq_mul_inv,
        ← Finset.sum_mul, hp, hmean]
      ring

/-- Jensen's inequality follows by discarding a proved nonnegative remainder. -/
theorem finite_reciprocal_lower_bound {ι : Type*} (s : Finset ι) (p z : ι → ℝ)
    {a : ℝ} (ha : 0 < a) (hz : ∀ i ∈ s, 0 < z i)
    (hp0 : ∀ i ∈ s, 0 ≤ p i) (hp : ∑ i ∈ s, p i = 1)
    (hmean : ∑ i ∈ s, p i * z i = a) :
    1 / a ≤ ∑ i ∈ s, p i * (1 / z i) := by
  rw [finite_reciprocal_gap s p z ha hz hp hmean]
  have hrem : 0 ≤ ∑ i ∈ s, p i * ((z i - a) ^ 2 / z i) := by
    apply Finset.sum_nonneg
    intro i hi
    exact mul_nonneg (hp0 i hi) (div_nonneg (sq_nonneg _) (hz i hi).le)
  exact le_add_of_nonneg_right (div_nonneg hrem (sq_nonneg a))

/-- The trace-normalized value for a finite crossing distribution and tail. -/
def transportValue {ι : Type*} (s : Finset ι) (p x y : ι → ℝ) (tail : ℝ) : ℝ :=
  tail + (∑ i ∈ s, p i * (1 / x i + 1 / y i)) / 2

def edgeBudget {ι : Type*} (s : Finset ι) (p x y : ι → ℝ) : ℝ :=
  (∑ i ∈ s, p i * edgeGap (x i) (y i)) / 2

def spreadBudget {ι : Type*} (s : Finset ι) (p x y : ι → ℝ) (r : ℝ) : ℝ :=
  (∑ i ∈ s, p i * ((x i + y i - 4 * r) ^ 2 / (x i + y i - 1))) /
    (2 * (4 * r - 1) ^ 2)

/-- Exact finite version of the three-term endpoint budget. The crossing mean,
normalization and positive cutoff denominator are explicit hypotheses. -/
theorem finite_transport_budget {ι : Type*} (s : Finset ι) (p x y : ι → ℝ)
    (r tail : ℝ) (hr : 0 < 4 * r - 1)
    (hx : ∀ i ∈ s, 0 < x i) (hy : ∀ i ∈ s, 1 ≤ y i)
    (hp : ∑ i ∈ s, p i = 1)
    (hmean : ∑ i ∈ s, p i * (x i + y i) = 4 * r) :
    transportValue s p x y tail = 2 * r / (4 * r - 1) + tail +
      edgeBudget s p x y + spreadBudget s p x y r := by
  have hmean' : (∑ i ∈ s, p i * (x i + y i - 1)) = 4 * r - 1 := by
    simp_rw [mul_sub, mul_one, Finset.sum_sub_distrib]
    rw [hmean, hp]
  have hj := finite_reciprocal_gap s p (fun i => x i + y i - 1) hr
    (fun i hi => crossing_denominator_pos (hx i hi) (hy i hi)) hp hmean'
  have hedges : (∑ i ∈ s, p i * (1 / x i + 1 / y i)) =
      1 + (∑ i ∈ s, p i * (1 / (x i + y i - 1))) +
        ∑ i ∈ s, p i * edgeGap (x i) (y i) := by
    calc
      _ = ∑ i ∈ s, p i * (1 + 1 / (x i + y i - 1) + edgeGap (x i) (y i)) := by
        apply Finset.sum_congr rfl
        intro i hi
        rw [reciprocal_edge_identity (hx i hi) (hy i hi)]
      _ = _ := by simp only [mul_add, mul_one, Finset.sum_add_distrib, hp]
  have hsub : ∀ i : ι, x i + y i - 1 - (4 * r - 1) = x i + y i - 4 * r := by
    intro i
    ring
  simp_rw [hsub] at hj
  unfold transportValue edgeBudget spreadBudget
  rw [hedges, hj]
  field_simp
  nlinarith [ne_of_gt hr]

theorem edgeBudget_nonneg {ι : Type*} (s : Finset ι) (p x y : ι → ℝ)
    (hp : ∀ i ∈ s, 0 ≤ p i) (hx : ∀ i ∈ s, 0 < x i)
    (hx1 : ∀ i ∈ s, x i ≤ 1) (hy : ∀ i ∈ s, 1 ≤ y i) :
    0 ≤ edgeBudget s p x y := by
  unfold edgeBudget
  apply div_nonneg _ (by norm_num)
  exact Finset.sum_nonneg fun i hi =>
    mul_nonneg (hp i hi) (edgeGap_nonneg (hx i hi) (hx1 i hi) (hy i hi))

theorem spreadBudget_nonneg {ι : Type*} (s : Finset ι) (p x y : ι → ℝ) (r : ℝ)
    (hp : ∀ i ∈ s, 0 ≤ p i) (hx : ∀ i ∈ s, 0 < x i)
    (hy : ∀ i ∈ s, 1 ≤ y i) : 0 ≤ spreadBudget s p x y r := by
  unfold spreadBudget
  apply div_nonneg _ (mul_nonneg (by norm_num) (sq_nonneg _))
  exact Finset.sum_nonneg fun i hi => mul_nonneg (hp i hi)
    (div_nonneg (sq_nonneg _) (crossing_denominator_pos (hx i hi) (hy i hi)).le)

/-- The finite transport lower bound follows from the exact budget and the
crossing support constraints; none of the remainders is simply postulated. -/
theorem finite_transport_lower_bound {ι : Type*} (s : Finset ι) (p x y : ι → ℝ)
    (r tail : ℝ) (hr : 0 < 4 * r - 1) (htail : 0 ≤ tail)
    (hx : ∀ i ∈ s, 0 < x i) (hx1 : ∀ i ∈ s, x i ≤ 1)
    (hy : ∀ i ∈ s, 1 ≤ y i) (hp0 : ∀ i ∈ s, 0 ≤ p i)
    (hp : ∑ i ∈ s, p i = 1)
    (hmean : ∑ i ∈ s, p i * (x i + y i) = 4 * r) :
    2 * r / (4 * r - 1) ≤ transportValue s p x y tail := by
  rw [finite_transport_budget s p x y r tail hr hx hy hp hmean]
  have hedge := edgeBudget_nonneg s p x y hp0 hx hx1 hy
  have hspread := spreadBudget_nonneg s p x y r hp0 hx hy
  linarith

/-- Exact missing budget. This equivalence does not assert that the budget is paid. -/
theorem finite_transport_endpoint_iff {ι : Type*} (s : Finset ι) (p x y : ι → ℝ)
    (r tail : ℝ) (hr : 0 < 4 * r - 1)
    (hx : ∀ i ∈ s, 0 < x i) (hy : ∀ i ∈ s, 1 ≤ y i)
    (hp : ∑ i ∈ s, p i = 1)
    (hmean : ∑ i ∈ s, p i * (x i + y i) = 4 * r) :
    1 ≤ transportValue s p x y tail ↔
      (2 * r - 1) / (4 * r - 1) ≤ tail + edgeBudget s p x y + spreadBudget s p x y r := by
  rw [finite_transport_budget s p x y r tail hr hx hy hp hmean]
  have hsplit : 2 * r / (4 * r - 1) + (2 * r - 1) / (4 * r - 1) = 1 := by
    rw [← add_div]
    convert div_self (ne_of_gt hr) using 1
    ring
  constructor <;> intro h <;> linarith

/-- Finite-vector angular defect is nonnegative, including zero vectors. -/
theorem angular_defect_nonneg {ι : Type*} (s : Finset ι) (u v : ι → ℝ) :
    0 ≤ Real.sqrt (∑ i ∈ s, u i ^ 2) * Real.sqrt (∑ i ∈ s, v i ^ 2) -
      ∑ i ∈ s, u i * v i := by
  have hu : 0 ≤ ∑ i ∈ s, u i ^ 2 := Finset.sum_nonneg fun i _ => sq_nonneg (u i)
  have hv : 0 ≤ ∑ i ∈ s, v i ^ 2 := Finset.sum_nonneg fun i _ => sq_nonneg (v i)
  have hcs := Finset.sum_mul_sq_le_sq_mul_sq s u v
  have hs : (Real.sqrt (∑ i ∈ s, u i ^ 2) * Real.sqrt (∑ i ∈ s, v i ^ 2)) ^ 2 =
      (∑ i ∈ s, u i ^ 2) * (∑ i ∈ s, v i ^ 2) := by
    rw [mul_pow, Real.sq_sqrt hu, Real.sq_sqrt hv]
  have hpos := mul_nonneg (Real.sqrt_nonneg (∑ i ∈ s, u i ^ 2))
    (Real.sqrt_nonneg (∑ i ∈ s, v i ^ 2))
  nlinarith

/-- Exact decomposition of vector edge energy into density energy and angular defect. -/
theorem edge_energy_identity {ι : Type*} (s : Finset ι) (u v : ι → ℝ) :
    (∑ i ∈ s, (u i - v i) ^ 2) =
      (Real.sqrt (∑ i ∈ s, u i ^ 2) - Real.sqrt (∑ i ∈ s, v i ^ 2)) ^ 2 +
      2 * (Real.sqrt (∑ i ∈ s, u i ^ 2) * Real.sqrt (∑ i ∈ s, v i ^ 2) -
        ∑ i ∈ s, u i * v i) := by
  have hu : 0 ≤ ∑ i ∈ s, u i ^ 2 := Finset.sum_nonneg fun i _ => sq_nonneg (u i)
  have hv : 0 ≤ ∑ i ∈ s, v i ^ 2 := Finset.sum_nonneg fun i _ => sq_nonneg (v i)
  have hpoint : ∀ i : ι, (u i - v i) ^ 2 = u i ^ 2 + v i ^ 2 - 2 * (u i * v i) := by
    intro i
    ring
  simp_rw [hpoint]
  simp only [Finset.sum_sub_distrib, Finset.sum_add_distrib, ← Finset.mul_sum, sub_sq,
    Real.sq_sqrt hu, Real.sq_sqrt hv]
  ring

/-- Passing from a real vector field to its length decreases each edge energy. -/
theorem density_edge_energy_le {ι : Type*} (s : Finset ι) (u v : ι → ℝ) :
    (Real.sqrt (∑ i ∈ s, u i ^ 2) - Real.sqrt (∑ i ∈ s, v i ^ 2)) ^ 2 ≤
      ∑ i ∈ s, (u i - v i) ^ 2 := by
  rw [edge_energy_identity]
  have h := angular_defect_nonneg s u v
  linarith

/-- Square completion at a positive pivot retains the signed Schur remainder. -/
theorem schur_square_completion {a : ℝ} (b c x y : ℝ) (ha : 0 < a) :
    a * x ^ 2 + 2 * b * x * y + c * y ^ 2 =
      a * (x + b / a * y) ^ 2 + (c - b ^ 2 / a) * y ^ 2 := by
  field_simp
  nlinarith [ne_of_gt ha]

/-- Positivity of the full two-variable quadratic form is equivalent to the
Schur complement condition, assuming a strictly positive first pivot. -/
theorem schur_nonnegative_iff {a b c : ℝ} (ha : 0 < a) :
    (∀ x y : ℝ, 0 ≤ a * x ^ 2 + 2 * b * x * y + c * y ^ 2) ↔
      0 ≤ c - b ^ 2 / a := by
  constructor
  · intro h
    have h' := h (-b / a) 1
    rw [schur_square_completion b c (-b / a) 1 ha] at h'
    simpa [neg_div] using h'
  · intro h x y
    rw [schur_square_completion b c x y ha]
    exact add_nonneg (mul_nonneg ha.le (sq_nonneg _)) (mul_nonneg h (sq_nonneg _))

/-- A negative Schur complement supplies an explicit negative direction. -/
theorem schur_negative_direction {a b c : ℝ} (ha : 0 < a)
    (hc : c - b ^ 2 / a < 0) :
    ∃ x y : ℝ, a * x ^ 2 + 2 * b * x * y + c * y ^ 2 < 0 := by
  refine ⟨-b / a, 1, ?_⟩
  rw [schur_square_completion b c (-b / a) 1 ha]
  simpa [neg_div] using hc

/-- Local inclusion-probability difference for a canonical fermion ratio.
The separate Newton inequality is an explicit input to the next theorem. -/
theorem fermion_difference_identity {a b c z : ℝ} (ha : 0 ≤ a) (hb : 0 < b)
    (hc : 0 ≤ c) (hz : 0 < z) :
    z * b / (c + z * b) - z * a / (b + z * a) =
      z * (b ^ 2 - a * c) / ((c + z * b) * (b + z * a)) := by
  have hd1 : 0 < c + z * b := add_pos_of_nonneg_of_pos hc (mul_pos hz hb)
  have hd2 : 0 < b + z * a := add_pos_of_pos_of_nonneg hb (mul_nonneg hz.le ha)
  field_simp
  nlinarith [ne_of_gt hd1, ne_of_gt hd2]

theorem fermion_difference_nonneg {a b c z : ℝ} (ha : 0 ≤ a) (hb : 0 < b)
    (hc : 0 ≤ c) (hz : 0 < z) (hnewton : a * c ≤ b ^ 2) :
    0 ≤ z * b / (c + z * b) - z * a / (b + z * a) := by
  rw [fermion_difference_identity ha hb hc hz]
  apply div_nonneg (mul_nonneg hz.le (sub_nonneg.mpr hnewton))
  exact mul_nonneg (add_nonneg hc (mul_nonneg hz.le hb.le))
    (add_nonneg hb.le (mul_nonneg hz.le ha))

/-- A signed block of total mass zero pairs nonnegatively with every decreasing
kernel if its positive part lies to the left of its negative part. This is a
finite signed-measure statement; no spectral realization is asserted. -/
theorem decreasing_kernel_signed_block {ι : Type*} (s : Finset ι)
    (w x : ι → ℝ) (kernel : ℝ → ℝ) (pivot : ℝ)
    (hk : Antitone kernel) (hmass : ∑ i ∈ s, w i = 0)
    (hleft : ∀ i ∈ s, x i ≤ pivot → 0 ≤ w i)
    (hright : ∀ i ∈ s, pivot < x i → w i ≤ 0) :
    0 ≤ ∑ i ∈ s, w i * kernel (x i) := by
  have hcancel : (∑ i ∈ s, w i * (kernel (x i) - kernel pivot)) =
      ∑ i ∈ s, w i * kernel (x i) := by
    simp only [mul_sub, Finset.sum_sub_distrib, ← Finset.sum_mul, hmass, zero_mul, sub_zero]
  rw [← hcancel]
  apply Finset.sum_nonneg
  intro i hi
  by_cases hx : x i ≤ pivot
  · exact mul_nonneg (hleft i hi hx) (sub_nonneg.mpr (hk hx))
  · exact mul_nonneg_of_nonpos_of_nonpos (hright i hi (lt_of_not_ge hx))
      (sub_nonpos.mpr (hk (le_of_not_ge hx)))

/-- The rectangular density estimate and the total-energy budget imply the
sharper squared bound. The analytic hypotheses `J ≤ 7 * τ` and `J + τ ≤ M`
are explicit; this theorem does not prove them for a grid or a domain. -/
theorem rectangular_density_squared_bound {J τ M : ℝ}
    (hJ : 0 ≤ J) (hτ : 0 ≤ τ) (hrect : J ≤ 7 * τ) (htotal : J + τ ≤ M) :
    8 * J ^ 2 ≤ 49 * M * τ := by
  have hfactor : 49 * τ * (J + τ) - 8 * J ^ 2 =
      (7 * τ - J) * (8 * J + 7 * τ) := by ring
  have hprod : 0 ≤ (7 * τ - J) * (8 * J + 7 * τ) :=
    mul_nonneg (sub_nonneg.mpr hrect) (by positivity)
  have hbudget := mul_nonneg hτ (sub_nonneg.mpr htotal)
  nlinarith

end

end Polya.Mechanisms
