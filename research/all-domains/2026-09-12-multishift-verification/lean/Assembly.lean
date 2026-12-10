import MultishiftAudit.Dual
import MultishiftAudit.Interval
import MultishiftAudit.Witness
import MultishiftAudit.SplineCost
import Polya.Statement

/-!
# Exact target and compatibility of the formal proof components

`UniversalMultishiftBound` uses the original project's concrete variational
eigenvalues. It is a proposition definition, not an axiom or proved theorem.
The theorems below join the independently checked scalar modules. The actual
Dirichlet/Fourier realization and full integer certificate replay remain
separate obligations, never silently assumed to be established here.
-/

namespace Polya.MultishiftAssembly

noncomputable section
open scoped BigOperators
open MeasureTheory

/-- The precise all-domain strict theorem audited analytically in this task. -/
def UniversalMultishiftBound : Prop :=
  ∀ Ω : Set Polya.Plane, IsOpen Ω → Bornology.IsBounded Ω → Ω.Nonempty →
    ∀ k : ℕ, 1 ≤ k →
      Polya.MultishiftWitness.coefficient * Real.pi * (k : ℝ) / Polya.area Ω <
        Polya.dirichletEigenvalue Ω k

/-- The enclosure and integral modules use exactly the same actual kernel. -/
theorem kernel_agreement (W : ℝ → ℝ) (τ q s : ℝ) (hτ : 0 ≤ τ) :
    Polya.MultishiftInterval.kernel W τ q s =
      Polya.MultishiftDual.kernel τ W (Polya.MultishiftDual.radius s τ) q := by
  unfold Polya.MultishiftInterval.kernel Polya.MultishiftInterval.h
    Polya.MultishiftDual.kernel Polya.MultishiftDual.hWeight
    Polya.MultishiftDual.radius
  rw [Real.sq_sqrt (add_nonneg (sq_nonneg s) hτ)]

/-- A bound on the actual residual translates to exactly the dual premise
used by the integral theorem, with rho=499/500 and the correct moment sign. -/
theorem residual_to_dual {ι : Type*} (T : Finset ι) (τ : ι → ℝ)
    (W : ι → ℝ → ℝ) (V μ : ℝ → ℝ) (q s : ℝ)
    (hτ : ∀ t ∈ T, 0 ≤ τ t)
    (hr : -(1:ℝ)/500 ≤ Polya.MultishiftInterval.residual T τ W V μ q s) :
    Polya.MultishiftWitness.rho + μ s * (s^2-q^2) ≤
      V q + ∑ t ∈ T, Polya.MultishiftDual.kernel (τ t) (W t)
        (Polya.MultishiftDual.radius s (τ t)) q := by
  have hk : (∑ t ∈ T, Polya.MultishiftInterval.kernel (W t) (τ t) q s) =
      ∑ t ∈ T, Polya.MultishiftDual.kernel (τ t) (W t)
        (Polya.MultishiftDual.radius s (τ t)) q := by
    apply Finset.sum_congr rfl
    intro t ht
    exact kernel_agreement _ _ _ _ (hτ t ht)
  unfold Polya.MultishiftInterval.residual at hr
  rw [hk] at hr
  unfold Polya.MultishiftWitness.rho
  have hm : μ s * (s^2-q^2) = -(μ s * (q^2-s^2)) := by ring
  rw [hm]
  linarith

/-- A complete rectangle certificate plus the proved unbounded tail covers
all positive q and every 0<s<=1. The rectangle premise is explicit because
the stored million-leaf integer certificate has not yet been replayed in Lean. -/
theorem full_dual_of_rectangle {ι : Type*} (T : Finset ι) (τ : ι → ℝ)
    (W : ι → ℝ → ℝ) (V μ : ℝ → ℝ)
    (hτ : ∀ t ∈ T, 0 ≤ τ t)
    (hW : ∀ t ∈ T, ∀ r, 0 ≤ r → 0 ≤ W t r)
    (hV : ∀ q > 0, 0 ≤ V q)
    (hμ : ∀ s, 0 < s → s ≤ 1 → (1:ℝ)/3 ≤ μ s)
    (hrectangle : ∀ q, 0 < q → q ≤ 2 → ∀ s, 0 < s → s ≤ 1 →
      -(1:ℝ)/500 ≤ Polya.MultishiftInterval.residual T τ W V μ q s) :
    ∀ q > 0, ∀ s, 0 < s → s ≤ 1 →
      Polya.MultishiftWitness.rho + μ s * (s^2-q^2) ≤
        V q + ∑ t ∈ T, Polya.MultishiftDual.kernel (τ t) (W t)
          (Polya.MultishiftDual.radius s (τ t)) q := by
  intro q hq s hs hs1
  apply residual_to_dual T τ W V μ q s hτ
  by_cases hq2 : q ≤ 2
  · exact hrectangle q hq hq2 s hs hs1
  · have htail := Polya.MultishiftInterval.residual_tail T τ W V μ
      (le_of_lt (lt_of_not_ge hq2)) hs hs1 hτ hW (hV q hq) (hμ s hs hs1)
    linarith

/-- Full sum of the actual radial affine-cell integrals over all witness
rows. The normalization includes both the coordinate scale and its Jacobian. -/
theorem sum_segment_integrals_eq_rawCost :
    (∑ j ∈ Finset.range 9, ∑ i ∈ Finset.range 120,
      (∫ x in (0:ℝ)..1,
        2 * (((i:ℝ)+x)/40) *
          (((1-x)*((Polya.MultishiftWitness.values[j]!)[i]! : ℝ) +
            x*((Polya.MultishiftWitness.values[j]!)[i+1]! : ℝ))/1073741824) / 40)) =
      Polya.MultishiftWitness.rawCost := by
  simp_rw [Polya.MultishiftSplineCost.affine_radial_segment_scaled]
  rw [← Polya.MultishiftWitness.rawCost_from_knots]
  simp only [Polya.MultishiftWitness.weightedNumerator, Nat.cast_sum,
    Nat.cast_add, Nat.cast_mul, Nat.cast_ofNat, Nat.cast_one, Finset.sum_div]

end

end Polya.MultishiftAssembly
