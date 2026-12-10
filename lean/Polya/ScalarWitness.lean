import Mathlib.Tactic
import Mathlib.MeasureTheory.Integral.IntervalIntegral.FundThmCalculus

/-!
# Exact algebra for a scalar-relaxation obstruction

This file does NOT prove `Polya.PlanarDirichletPolya` and does NOT construct
a planar domain.  It records exact real algebra for the triangular profile
`φ(x) = (3-x)/4` on `[0,3]`, extended by zero for `x > 3`.

Its mass and first moment are both `9/8`, whereas the desired scalar bound
would be `1`.  The corresponding interval integrals on `[0,3]`, including
the required derivative and integrability assertions, are formalized below.

The `allShiftedCaps` lemma combines the algebraic cases of every directional
shifted cap for the truncated profile.  The geometric facts needed to
instantiate it (the triangle and parallelogram identities for the two shifted
radii) are not formalized here.  No assertion identifies the profile with a
Dirichlet spectral family or its formal area with a supporting domain.
-/

namespace Polya.ScalarWitness

noncomputable section

def profilePolynomial (x : ℝ) : ℝ := (3 - x) / 4

/-- The energy-variable profile; its intended domain is `x ≥ 0`. -/
def profile (x : ℝ) : ℝ := if x ≤ 3 then profilePolynomial x else 0

theorem profile_nonneg {x : ℝ} (hx : x ≤ 3) :
    0 ≤ profilePolynomial x := by
  unfold profilePolynomial
  linarith

theorem profile_le_three_quarters {x : ℝ} (hx : 0 ≤ x) :
    profilePolynomial x ≤ 3 / 4 := by
  unfold profilePolynomial
  linarith

theorem jointCapIdentity (x : ℝ) :
    (1 + x) * profilePolynomial x = 1 - (x - 1) ^ 2 / 4 := by
  unfold profilePolynomial
  ring

theorem jointCap (x : ℝ) :
    (1 + x) * profilePolynomial x ≤ 1 := by
  rw [jointCapIdentity]
  nlinarith [sq_nonneg (x - 1)]

theorem strictZeroOccupancy : profilePolynomial 0 = 3 / 4 ∧
    profilePolynomial 0 < 1 := by
  norm_num [profilePolynomial]

theorem convexWeights {x : ℝ} (hx : 0 ≤ x) (hx3 : x ≤ 3) :
    0 ≤ profilePolynomial x ∧ 0 ≤ x * profilePolynomial x ∧
    0 ≤ 1 - (1 + x) * profilePolynomial x ∧
    profilePolynomial x + x * profilePolynomial x +
      (1 - (1 + x) * profilePolynomial x) = 1 := by
  refine ⟨profile_nonneg hx3, mul_nonneg hx (profile_nonneg hx3), ?_, ?_⟩
  · linarith [jointCap x]
  · ring

/-- These are the polynomial antiderivatives used in the report. -/
def massPrimitive (x : ℝ) : ℝ := 3 * x / 4 - x ^ 2 / 8
def momentPrimitive (x : ℝ) : ℝ := 3 * x ^ 2 / 8 - x ^ 3 / 12

theorem massEndpoint : massPrimitive 3 - massPrimitive 0 = 9 / 8 := by
  norm_num [massPrimitive]

theorem momentEndpoint : momentPrimitive 3 - momentPrimitive 0 = 9 / 8 := by
  norm_num [momentPrimitive]

theorem massPrimitive_hasDerivAt (x : ℝ) :
    HasDerivAt massPrimitive (profilePolynomial x) x := by
  unfold massPrimitive profilePolynomial
  convert (((hasDerivAt_id x).const_mul 3).div_const 4).sub
    (((hasDerivAt_id x).pow 2).div_const 8) using 1
  simp only [id_eq]
  ring

theorem momentPrimitive_hasDerivAt (x : ℝ) :
    HasDerivAt momentPrimitive (x * profilePolynomial x) x := by
  unfold momentPrimitive profilePolynomial
  convert ((((hasDerivAt_id x).pow 2).const_mul 3).div_const 8).sub
    (((hasDerivAt_id x).pow 3).div_const 12) using 1
  simp only [id_eq]
  ring

theorem massIntegral : (∫ x in (0 : ℝ)..3, profilePolynomial x) = 9 / 8 := by
  calc
    (∫ x in (0 : ℝ)..3, profilePolynomial x) = massPrimitive 3 - massPrimitive 0 := by
      apply intervalIntegral.integral_eq_sub_of_hasDerivAt
      · intro x _
        exact massPrimitive_hasDerivAt x
      · apply Continuous.intervalIntegrable
        unfold profilePolynomial
        fun_prop
    _ = 9 / 8 := massEndpoint

theorem momentIntegral : (∫ x in (0 : ℝ)..3, x * profilePolynomial x) = 9 / 8 := by
  calc
    (∫ x in (0 : ℝ)..3, x * profilePolynomial x) =
        momentPrimitive 3 - momentPrimitive 0 := by
      apply intervalIntegral.integral_eq_sub_of_hasDerivAt
      · intro x _
        exact momentPrimitive_hasDerivAt x
      · apply Continuous.intervalIntegrable
        unfold profilePolynomial
        fun_prop
    _ = 9 / 8 := momentEndpoint

theorem normalizedMomentData :
    (8 / 9 : ℝ) * (9 / 8) = 1 ∧
    (1 : ℝ) < 9 / 8 ∧ (8 / 9 : ℝ) < 1 := by
  norm_num

/-- A sum-of-squares identity that controls the single active shifted term. -/
theorem oneActiveIdentity (a q : ℝ) :
    2 * a ^ 2 * (1 + q ^ 2) - ((a + q) ^ 2 + a ^ 2 - 1) =
      (a * q - 1) ^ 2 + (a ^ 2 - 1) * q ^ 2 := by
  ring

theorem oneActiveCap {a q r : ℝ} (ha : 1 ≤ a) (hq : 0 ≤ q)
    (hq3 : q ^ 2 ≤ 3) (hr : 0 ≤ r) (htriangle : r ≤ a + q) :
    ((r ^ 2 + a ^ 2 - 1) / (2 * a ^ 2)) *
      profilePolynomial (q ^ 2) ≤ 1 := by
  have ha2 : 1 ≤ a ^ 2 := by nlinarith
  have hden : 0 < 2 * a ^ 2 := by nlinarith
  have hr2 : r ^ 2 ≤ (a + q) ^ 2 := by nlinarith
  have hrest : 0 ≤ (a * q - 1) ^ 2 + (a ^ 2 - 1) * q ^ 2 :=
    add_nonneg (sq_nonneg _) (mul_nonneg (sub_nonneg.mpr ha2) (sq_nonneg _))
  rw [← oneActiveIdentity] at hrest
  have hcoeff : (r ^ 2 + a ^ 2 - 1) / (2 * a ^ 2) ≤ 1 + q ^ 2 := by
    apply (div_le_iff₀ hden).2
    nlinarith
  exact (mul_le_mul_of_nonneg_right hcoeff (profile_nonneg hq3)).trans
    (jointCap (q ^ 2))

/-- If both terms lie in the support, only their sum of squared radii matters. -/
theorem twoActiveIdentity (s x z : ℝ) (hs : x + z = 2 * s) :
    (s - 1) * (profilePolynomial x + profilePolynomial z) =
      (1 - (s - 2) ^ 2) / 2 := by
  unfold profilePolynomial
  have hz : z = 2 * s - x := by linarith
  rw [hz]
  ring

theorem twoActiveCap {a s x z : ℝ} (ha : 1 ≤ a) (hs : x + z = 2 * s) :
    ((s - 1) / (2 * a ^ 2)) *
      (profilePolynomial x + profilePolynomial z) ≤ 1 := by
  have ha2 : 1 ≤ a ^ 2 := by nlinarith
  have hden : 0 < 2 * a ^ 2 := by nlinarith
  rw [div_mul_eq_mul_div]
  apply (div_le_iff₀ hden).2
  rw [twoActiveIdentity s x z hs]
  nlinarith [sq_nonneg (s - 2)]

/-- All shifts and directions, expressed through the two squared distances.
The hypotheses are exactly the elementary geometric data used in the report. -/
theorem allShiftedCaps {a r qm qp : ℝ} (ha : 1 ≤ a) (hr : 0 ≤ r)
    (hm : 0 ≤ qm) (hp : 0 ≤ qp)
    (htriangle_m : r ≤ a + qm) (htriangle_p : r ≤ a + qp)
    (hsum : qm ^ 2 + qp ^ 2 = 2 * (r ^ 2 + a ^ 2)) :
    ((r ^ 2 + a ^ 2 - 1) / (2 * a ^ 2)) *
      (profile (qm ^ 2) + profile (qp ^ 2)) ≤ 1 := by
  by_cases hm3 : qm ^ 2 ≤ 3
  · by_cases hp3 : qp ^ 2 ≤ 3
    · simpa only [profile, if_pos hm3, if_pos hp3] using twoActiveCap ha hsum
    · simpa only [profile, if_pos hm3, if_neg hp3, add_zero] using
        oneActiveCap ha hm hm3 hr htriangle_m
  · by_cases hp3 : qp ^ 2 ≤ 3
    · simpa only [profile, if_neg hm3, if_pos hp3, zero_add] using
        oneActiveCap ha hp hp3 hr htriangle_p
    · simp only [profile, if_neg hm3, if_neg hp3, zero_add, mul_zero]
      norm_num

theorem profile_eq_on_support :
    Set.EqOn profile profilePolynomial (Set.uIcc (0 : ℝ) 3) := by
  intro x hx
  simp only [Set.uIcc_of_le (by norm_num : (0 : ℝ) ≤ 3), Set.mem_Icc] at hx
  simp only [profile, if_pos hx.2]

theorem profileMass : (∫ x in (0 : ℝ)..3, profile x) = 9 / 8 := by
  rw [intervalIntegral.integral_congr profile_eq_on_support]
  exact massIntegral

theorem profileMoment : (∫ x in (0 : ℝ)..3, x * profile x) = 9 / 8 := by
  have heq : Set.EqOn (fun x : ℝ => x * profile x)
      (fun x => x * profilePolynomial x) (Set.uIcc (0 : ℝ) 3) := by
    intro x hx
    change x * profile x = x * profilePolynomial x
    rw [profile_eq_on_support hx]
  rw [intervalIntegral.integral_congr heq]
  exact momentIntegral

theorem profileMassSurplus : 1 < ∫ x in (0 : ℝ)..3, profile x := by
  rw [profileMass]
  norm_num

theorem profileScalarCaps {x : ℝ} (hx : 0 ≤ x) :
    0 ≤ profile x ∧ profile x ≤ 3 / 4 ∧ (1 + x) * profile x ≤ 1 := by
  by_cases hx3 : x ≤ 3
  · simp only [profile, if_pos hx3]
    exact ⟨profile_nonneg hx3, profile_le_three_quarters hx, jointCap x⟩
  · simp only [profile, if_neg hx3, mul_zero]
    norm_num

end

end Polya.ScalarWitness
