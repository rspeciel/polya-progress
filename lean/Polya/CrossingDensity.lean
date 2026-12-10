import Polya.Elimination

/-!
# Finite skew contraction and radial residual control

The statements are pointwise finite-vector identities and inequalities. A
skew matrix has zero radial contraction, so subtracting its action cannot
change the radial part of a derivative vector. Finite Cauchy--Schwarz then
bounds that radial part by the full residual energy.

No derivative, Sobolev function, spectral projection, or integral is postulated
by this module. The radial quotient is defined as zero at zero mass, agreeing
with Lean's real-division convention and the proved finite inequality.
-/

namespace Polya.CrossingDensity

noncomputable section

open scoped BigOperators
open Polya.Elimination

variable {α κ : Type*}

def dot (s : Finset α) (u v : α → ℝ) : ℝ := ∑ i ∈ s, u i * v i

theorem dot_apply_eq_quadratic (s : Finset α) (A : α → α → ℝ) (u : α → ℝ) :
    dot s u (applyMatrix s A u) = quadratic s A u := by
  simp only [dot, applyMatrix, quadratic, bilinear, Finset.mul_sum]
  apply Finset.sum_congr rfl
  intro i hi
  apply Finset.sum_congr rfl
  intro j hj
  ring

/-- The radial contraction with a finite real skew matrix vanishes exactly. -/
theorem skew_contraction (s : Finset α) (A : α → α → ℝ)
    (hA : ∀ i ∈ s, ∀ j ∈ s, A i j = -A j i) (u : α → ℝ) :
    dot s u (applyMatrix s A u) = 0 := by
  rw [dot_apply_eq_quadratic]
  have hneg : quadratic s A u = -quadratic s A u := by
    unfold quadratic bilinear
    calc
      _ = ∑ i ∈ s, ∑ j ∈ s, A j i * u j * u i := Finset.sum_comm
      _ = ∑ i ∈ s, ∑ j ∈ s, -(A i j * u i * u j) := by
        apply Finset.sum_congr rfl
        intro i hi
        apply Finset.sum_congr rfl
        intro j hj
        rw [hA j hj i hi]
        ring
      _ = _ := by simp only [Finset.sum_neg_distrib]
  linarith

/-- Skew subtraction preserves the radial component of an arbitrary vector. -/
theorem radial_contraction_invariant (s : Finset α) (A : α → α → ℝ)
    (hA : ∀ i ∈ s, ∀ j ∈ s, A i j = -A j i) (u d : α → ℝ) :
    dot s u (fun i => d i - applyMatrix s A u i) = dot s u d := by
  have hsub : dot s u (fun i => d i - applyMatrix s A u i) =
      dot s u d - dot s u (applyMatrix s A u) := by
    simp only [dot, mul_sub, Finset.sum_sub_distrib]
  rw [hsub, skew_contraction s A hA u, sub_zero]

/-- Cauchy--Schwarz controls the radial numerator after skew subtraction. -/
theorem radial_residual_sq_bound (s : Finset α) (A : α → α → ℝ)
    (hA : ∀ i ∈ s, ∀ j ∈ s, A i j = -A j i) (u d : α → ℝ) :
    dot s u d ^ 2 ≤ mass s u * mass s (fun i => d i - applyMatrix s A u i) := by
  have hcs : dot s u (fun i => d i - applyMatrix s A u i) ^ 2 ≤
      mass s u * mass s (fun i => d i - applyMatrix s A u i) :=
    Finset.sum_mul_sq_le_sq_mul_sq s u (fun i => d i - applyMatrix s A u i)
  rw [radial_contraction_invariant s A hA u d] at hcs
  exact hcs

/-- A radial squared component is controlled by the full skew-subtracted
residual. This includes zero mass and arbitrary (possibly empty) index sets. -/
theorem radial_residual_bound (s : Finset α) (A : α → α → ℝ)
    (hA : ∀ i ∈ s, ∀ j ∈ s, A i j = -A j i) (u d : α → ℝ) :
    dot s u d ^ 2 / mass s u ≤ mass s (fun i => d i - applyMatrix s A u i) := by
  by_cases hu : mass s u = 0
  · rw [hu, div_zero]
    exact mass_nonneg s _
  · have hu0 : 0 < mass s u := lt_of_le_of_ne (mass_nonneg s u) (Ne.symm hu)
    have hcs := radial_residual_sq_bound s A hA u d
    apply (div_le_iff₀ hu0).2
    nlinarith

/-- A positive regularized denominator at least the vector mass gives the same
bound, without ever dividing by zero. For Sobolev regularization use
`denominator = mass s u + ε²` with `ε > 0`. -/
theorem regularized_radial_residual_bound (s : Finset α) (A : α → α → ℝ)
    (hA : ∀ i ∈ s, ∀ j ∈ s, A i j = -A j i) (u d : α → ℝ)
    (denominator : ℝ) (hpos : 0 < denominator) (hmass : mass s u ≤ denominator) :
    dot s u d ^ 2 / denominator ≤ mass s (fun i => d i - applyMatrix s A u i) := by
  have hcs := radial_residual_sq_bound s A hA u d
  have hscale := mul_le_mul_of_nonneg_right hmass
    (mass_nonneg s (fun i => d i - applyMatrix s A u i))
  apply (div_le_iff₀ hpos).2
  nlinarith

/-- The pointwise radial estimate summed over arbitrary finitely many weighted
directions. The skew matrix may depend on the direction. -/
theorem weighted_radial_residual_bound (s : Finset α) (directions : Finset κ)
    (weight : κ → ℝ) (A : κ → α → α → ℝ) (u : α → ℝ) (d : κ → α → ℝ)
    (hw : ∀ k ∈ directions, 0 ≤ weight k)
    (hA : ∀ k ∈ directions, ∀ i ∈ s, ∀ j ∈ s, A k i j = -A k j i) :
    (∑ k ∈ directions, weight k * (dot s u (d k) ^ 2 / mass s u)) ≤
      ∑ k ∈ directions, weight k * mass s (fun i => d k i - applyMatrix s (A k) u i) := by
  apply Finset.sum_le_sum
  intro k hk
  exact mul_le_mul_of_nonneg_left (radial_residual_bound s (A k) (hA k hk) u (d k))
    (hw k hk)

/-- The regularized estimate in finitely many nonnegatively weighted directions. -/
theorem weighted_regularized_radial_residual_bound (s : Finset α) (directions : Finset κ)
    (weight : κ → ℝ) (A : κ → α → α → ℝ) (u : α → ℝ) (d : κ → α → ℝ)
    (hw : ∀ k ∈ directions, 0 ≤ weight k)
    (hA : ∀ k ∈ directions, ∀ i ∈ s, ∀ j ∈ s, A k i j = -A k j i)
    (denominator : ℝ) (hpos : 0 < denominator) (hmass : mass s u ≤ denominator) :
    (∑ k ∈ directions, weight k * (dot s u (d k) ^ 2 / denominator)) ≤
      ∑ k ∈ directions, weight k * mass s (fun i => d k i - applyMatrix s (A k) u i) := by
  apply Finset.sum_le_sum
  intro k hk
  exact mul_le_mul_of_nonneg_left
    (regularized_radial_residual_bound s (A k) (hA k hk) u (d k) denominator hpos hmass)
    (hw k hk)

end

end Polya.CrossingDensity
