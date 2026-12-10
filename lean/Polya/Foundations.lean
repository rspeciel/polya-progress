import Polya.Statement
import Mathlib.Analysis.Calculus.ContDiff.Basic
import Mathlib.Analysis.Calculus.FDeriv.Const
import Mathlib.MeasureTheory.Function.LocallyIntegrable
import Mathlib.Tactic

/-!
# Foundations for the variational Pólya statement

These theorems concern the exact definitions in `Polya.Statement`.
They do not assert the conjectural coefficient `4π`.
-/

noncomputable section

open MeasureTheory

namespace Polya

theorem IsTestFunction.continuous {Ω : Set Plane} {u : Plane → ℝ}
    (hu : IsTestFunction Ω u) : Continuous u :=
  (hu.1 0).continuous

theorem IsTestFunction.mass_integrable {Ω : Set Plane} {u : Plane → ℝ}
    (hu : IsTestFunction Ω u) : Integrable (fun x => (u x) ^ 2) volume := by
  have hc : HasCompactSupport (fun x => (u x) ^ 2) := by
    simpa only [pow_two, Pi.mul_apply] using hu.2.1.mul_right (f' := u)
  exact (hu.continuous.pow 2).integrable_of_hasCompactSupport hc

theorem IsTestFunction.energy_integrable {Ω : Set Plane} {u : Plane → ℝ}
    (hu : IsTestFunction Ω u) : Integrable (fun x => ‖fderiv ℝ u x‖ ^ 2) volume := by
  have hd : Continuous (fderiv ℝ u) := (hu.1 1).continuous_fderiv (by norm_num)
  have hs : HasCompactSupport (fderiv ℝ u) := hu.2.1.fderiv ℝ
  have hn : HasCompactSupport (fun x => ‖fderiv ℝ u x‖) := hs.norm
  have hc : HasCompactSupport (fun x => ‖fderiv ℝ u x‖ ^ 2) := by
    simpa only [pow_two, Pi.mul_apply] using hn.mul_right (f' := fun x => ‖fderiv ℝ u x‖)
  exact (hd.norm.pow 2).integrable_of_hasCompactSupport hc

theorem mass_nonneg (u : Plane → ℝ) : 0 ≤ mass u :=
  integral_nonneg (fun x => sq_nonneg (u x))

theorem dirichletEnergy_nonneg (u : Plane → ℝ) : 0 ≤ dirichletEnergy u :=
  integral_nonneg (fun x => sq_nonneg ‖fderiv ℝ u x‖)

theorem IsTestFunction.mass_pos {Ω : Set Plane} {u : Plane → ℝ}
    (hu : IsTestFunction Ω u) (hne : u ≠ 0) : 0 < mass u := by
  obtain ⟨x, hx⟩ : ∃ x, u x ≠ 0 := by
    by_contra h
    apply hne
    funext x
    simpa using not_exists_not.mp h x
  exact integral_pos_of_integrable_nonneg_nonzero
    (hu.continuous.pow 2) hu.mass_integrable (fun x => sq_nonneg (u x))
    (pow_ne_zero 2 hx)

theorem IsTestFunction.mass_eq_zero_iff {Ω : Set Plane} {u : Plane → ℝ}
    (hu : IsTestFunction Ω u) : mass u = 0 ↔ u = 0 := by
  constructor
  · intro h
    by_contra hn
    exact (hu.mass_pos hn).ne' h
  · intro h
    subst u
    simp [mass]

theorem area_pos {Ω : Set Plane} (ho : IsOpen Ω)
    (hb : Bornology.IsBounded Ω) (hne : Ω.Nonempty) : 0 < area Ω := by
  exact ENNReal.toReal_pos (ho.measure_ne_zero volume hne) hb.measure_lt_top.ne

theorem area_mono {Ω D : Set Plane} (hsub : D ⊆ Ω)
    (hb : Bornology.IsBounded Ω) : area D ≤ area Ω := by
  exact ENNReal.toReal_mono hb.measure_lt_top.ne (measure_mono hsub)

theorem IsTestFunction.mono {Ω D : Set Plane} {u : Plane → ℝ}
    (hu : IsTestFunction D u) (hsub : D ⊆ Ω) : IsTestFunction Ω u :=
  ⟨hu.1, hu.2.1, hu.2.2.trans hsub⟩

theorem IsTrialSpace.mono {Ω D : Set Plane} {k : ℕ}
    {V : Submodule ℝ (Plane → ℝ)} (hV : IsTrialSpace D k V)
    (hsub : D ⊆ Ω) : IsTrialSpace Ω k V :=
  ⟨hV.1, hV.2.1, fun u hu => (hV.2.2 u hu).mono hsub⟩

theorem rayleighUpperBounds_mono {Ω D : Set Plane} {k : ℕ}
    (hsub : D ⊆ Ω) : rayleighUpperBounds D k ⊆ rayleighUpperBounds Ω k := by
  rintro t ⟨V, hV, ht⟩
  exact ⟨V, hV.mono hsub, ht⟩

theorem IsTrialSpace.exists_ne_zero {Ω : Set Plane} {k : ℕ}
    {V : Submodule ℝ (Plane → ℝ)} (hV : IsTrialSpace Ω k V)
    (hk : 1 ≤ k) : ∃ u ∈ V, u ≠ (0 : Plane → ℝ) := by
  letI : FiniteDimensional ℝ V := hV.1
  have hp : 0 < Module.finrank ℝ V := hV.2.1 ▸ hk
  letI : Nontrivial V := Module.nontrivial_of_finrank_pos hp
  obtain ⟨u, hu⟩ := exists_ne (0 : V)
  refine ⟨u, u.property, ?_⟩
  intro he
  apply hu
  exact Subtype.ext he

theorem rayleighUpperBounds_nonneg {Ω : Set Plane} {k : ℕ} (hk : 1 ≤ k)
    {t : ℝ} (ht : t ∈ rayleighUpperBounds Ω k) : 0 ≤ t := by
  obtain ⟨V, hV, ht⟩ := ht
  obtain ⟨u, huV, hune⟩ := hV.exists_ne_zero hk
  have hm := (hV.2.2 u huV).mass_pos hune
  have he := dirichletEnergy_nonneg u
  have ht := ht u huV
  nlinarith

theorem rayleighUpperBounds_bddBelow {Ω : Set Plane} {k : ℕ}
    (hk : 1 ≤ k) : BddBelow (rayleighUpperBounds Ω k) :=
  ⟨0, fun _ ht => rayleighUpperBounds_nonneg hk ht⟩

/-- Nonnegativity is a foundation lemma, not a positive universal Pólya bound. -/
theorem dirichletEigenvalue_nonneg (Ω : Set Plane) {k : ℕ}
    (hk : 1 ≤ k) : 0 ≤ dirichletEigenvalue Ω k :=
  Real.sInf_nonneg (fun _ ht => rayleighUpperBounds_nonneg hk ht)

/-- Domain monotonicity, with the nonemptiness needed for a real infimum explicit. -/
theorem dirichletEigenvalue_antitone {Ω D : Set Plane} {k : ℕ}
    (hk : 1 ≤ k) (hsub : D ⊆ Ω) (hne : (rayleighUpperBounds D k).Nonempty) :
    dirichletEigenvalue Ω k ≤ dirichletEigenvalue D k :=
  csInf_le_csInf (rayleighUpperBounds_bddBelow hk) hne (rayleighUpperBounds_mono hsub)

end Polya
