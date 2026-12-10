import Polya.Foundations

/-!
# Exact localization of smooth trial spaces

A finite-dimensional space of compactly supported smooth functions has one
common compact support. Consequently compact-absorbing inner domain families
capture every Rayleigh certificate exactly. No eigenvalue convergence or
boundary regularity is assumed in these theorems.

The final sharp estimate is still an assumption wherever it is used below.
-/

noncomputable section

open MeasureTheory

namespace Polya

/-- Every finite-dimensional test space has a common compact support inside Ω. -/
theorem IsTrialSpace.common_compact_support {Ω : Set Plane} {k : ℕ}
    {V : Submodule ℝ (Plane → ℝ)} (hV : IsTrialSpace Ω k V) :
    ∃ K : Set Plane, IsCompact K ∧ K ⊆ Ω ∧ ∀ u ∈ V, tsupport u ⊆ K := by
  classical
  obtain ⟨s, hs⟩ := (Submodule.fg_iff_finiteDimensional V).mpr hV.1
  have hsV : ∀ u ∈ s, u ∈ V := by
    intro u hu
    rw [← hs]
    exact Submodule.subset_span hu
  let K : Set Plane := ⋃ u ∈ s, tsupport u
  have hK : IsCompact K := s.isCompact_biUnion fun u hu => (hV.2.2 u (hsV u hu)).2.1
  refine ⟨K, hK, ?_, ?_⟩
  · intro x hx
    obtain ⟨u, hu, hx⟩ := Set.mem_iUnion₂.mp hx
    exact (hV.2.2 u (hsV u hu)).2.2 hx
  · intro u hu
    rw [← hs] at hu
    induction hu using Submodule.span_induction with
    | mem u hu =>
        exact Set.subset_iUnion₂_of_subset u hu Set.Subset.rfl
    | zero => simp [tsupport]
    | add u v hu hv ihu ihv =>
        exact (tsupport_add u v).trans (Set.union_subset ihu ihv)
    | smul a u hu ihu =>
        exact (tsupport_smul_subset_right (fun _ : Plane => a) u).trans ihu

/-- A family absorbs the compact subsets of Ω using members contained in Ω. -/
def CompactAbsorbing (C : Set (Set Plane)) (Ω : Set Plane) : Prop :=
  ∀ K : Set Plane, IsCompact K → K ⊆ Ω →
    ∃ D ∈ C, D ⊆ Ω ∧ K ⊆ D

theorem IsTrialSpace.localize {C : Set (Set Plane)} {Ω : Set Plane} {k : ℕ}
    {V : Submodule ℝ (Plane → ℝ)} (hV : IsTrialSpace Ω k V)
    (hC : CompactAbsorbing C Ω) :
    ∃ D ∈ C, D ⊆ Ω ∧ IsTrialSpace D k V := by
  obtain ⟨K, hK, hKΩ, hVK⟩ := hV.common_compact_support
  obtain ⟨D, hDC, hDΩ, hKD⟩ := hC K hK hKΩ
  refine ⟨D, hDC, hDΩ, hV.1, hV.2.1, ?_⟩
  intro u hu
  exact ⟨(hV.2.2 u hu).1, (hV.2.2 u hu).2.1, (hVK u hu).trans hKD⟩

/-- Exact equality of certificate sets, not merely convergence of their infima. -/
theorem rayleighUpperBounds_localization {C : Set (Set Plane)} {Ω : Set Plane}
    {k : ℕ} (hC : CompactAbsorbing C Ω) :
    rayleighUpperBounds Ω k =
      {t | ∃ D ∈ C, D ⊆ Ω ∧ t ∈ rayleighUpperBounds D k} := by
  ext t
  constructor
  · rintro ⟨V, hV, ht⟩
    obtain ⟨D, hDC, hDΩ, hVD⟩ := hV.localize hC
    exact ⟨D, hDC, hDΩ, V, hVD, ht⟩
  · rintro ⟨D, hDC, hDΩ, ht⟩
    exact rayleighUpperBounds_mono hDΩ ht

theorem IsTestFunction.domain_nonempty {Ω : Set Plane} {u : Plane → ℝ}
    (hu : IsTestFunction Ω u) (hne : u ≠ 0) : Ω.Nonempty := by
  obtain ⟨x, hx⟩ : ∃ x, u x ≠ 0 := by
    by_contra h
    apply hne
    funext x
    simpa using not_exists_not.mp h x
  exact ⟨x, hu.2.2 (subset_tsupport u hx)⟩

theorem IsTrialSpace.domain_nonempty {Ω : Set Plane} {k : ℕ}
    {V : Submodule ℝ (Plane → ℝ)} (hV : IsTrialSpace Ω k V)
    (hk : 1 ≤ k) : Ω.Nonempty := by
  obtain ⟨u, huV, hune⟩ := hV.exists_ne_zero hk
  exact (hV.2.2 u huV).domain_nonempty hune

/-- This separates the real-infimum side condition from the sharp mathematical
inequality. Neither conjunct on the right is assumed globally. -/
theorem polya_at_iff {Ω : Set Plane} (ho : IsOpen Ω)
    (hb : Bornology.IsBounded Ω) (hne : Ω.Nonempty) {k : ℕ} (hk : 1 ≤ k) :
    4 * Real.pi * (k : ℝ) / area Ω ≤ dirichletEigenvalue Ω k ↔
      (rayleighUpperBounds Ω k).Nonempty ∧
        ∀ t ∈ rayleighUpperBounds Ω k, 4 * Real.pi * (k : ℝ) ≤ area Ω * t := by
  have hA := area_pos ho hb hne
  have hkp : (0 : ℝ) < k := by exact_mod_cast (Nat.zero_lt_of_lt hk)
  have hcp : 0 < 4 * Real.pi * (k : ℝ) / area Ω := by positivity
  constructor
  · intro h
    have hs : (rayleighUpperBounds Ω k).Nonempty := by
      by_contra he
      have heq : rayleighUpperBounds Ω k = ∅ := Set.not_nonempty_iff_eq_empty.mp he
      have hh : 4 * Real.pi * (k : ℝ) / area Ω ≤ 0 := by
        simpa [dirichletEigenvalue, heq] using h
      linarith
    refine ⟨hs, ?_⟩
    intro t ht
    have ht' := h.trans (csInf_le (rayleighUpperBounds_bddBelow hk) ht)
    exact (div_le_iff₀ hA).mp ht' |>.trans_eq (mul_comm t (area Ω))
  · rintro ⟨hs, hbnd⟩
    apply le_csInf hs
    intro t ht
    exact (div_le_iff₀ hA).mpr (by simpa [mul_comm] using hbnd t ht)

/-- Transfer the sharp certificate inequality from an inner compact-absorbing
family. The local sharp bounds are hypotheses, not established Pólya theorems. -/
theorem sharp_bound_of_compact_absorbing {C : Set (Set Plane)} {Ω : Set Plane}
    (hb : Bornology.IsBounded Ω) {k : ℕ} (hk : 1 ≤ k)
    (hC : CompactAbsorbing C Ω)
    (hsharp : ∀ D ∈ C, D ⊆ Ω →
      ∀ t ∈ rayleighUpperBounds D k, 4 * Real.pi * (k : ℝ) ≤ area D * t) :
    ∀ t ∈ rayleighUpperBounds Ω k, 4 * Real.pi * (k : ℝ) ≤ area Ω * t := by
  intro t ht
  rw [rayleighUpperBounds_localization hC] at ht
  obtain ⟨D, hDC, hDΩ, htD⟩ := ht
  exact (hsharp D hDC hDΩ t htD).trans
    (mul_le_mul_of_nonneg_right (area_mono hDΩ hb) (rayleighUpperBounds_nonneg hk htD))

/-- A formal reduction of the FULL target to any bounded-open family absorbing
all compact subsets of every target domain. For example, finite interior grid
unions have this geometric property; that particular construction is justified
in the accompanying mathematical report, not formalized in this file.

This theorem does not prove Pólya on the smaller family. Its right-hand side
remains a genuine sharp spectral conjecture. -/
theorem polya_iff_on_compact_absorbing_family (C : Set (Set Plane))
    (hshape : ∀ D ∈ C, IsOpen D ∧ Bornology.IsBounded D)
    (hcover : ∀ Ω : Set Plane, IsOpen Ω → Bornology.IsBounded Ω → Ω.Nonempty →
      CompactAbsorbing C Ω) :
    PlanarDirichletPolya ↔
      ∀ D ∈ C, D.Nonempty → ∀ k : ℕ, 1 ≤ k →
        4 * Real.pi * (k : ℝ) / area D ≤ dirichletEigenvalue D k := by
  constructor
  · intro h D hDC hne k hk
    exact h D (hshape D hDC).1 (hshape D hDC).2 hne k hk
  · intro h Ω ho hb hne k hk
    apply (polya_at_iff ho hb hne hk).2
    have hC := hcover Ω ho hb hne
    constructor
    · obtain ⟨x, hx⟩ := hne
      obtain ⟨D, hDC, hDΩ, hxD⟩ := hC {x} isCompact_singleton
        (Set.singleton_subset_iff.mpr hx)
      have hDn : D.Nonempty := ⟨x, hxD (Set.mem_singleton x)⟩
      have hlocal := (polya_at_iff (hshape D hDC).1 (hshape D hDC).2 hDn hk).mp
        (h D hDC hDn k hk)
      exact hlocal.1.mono (rayleighUpperBounds_mono hDΩ)
    · apply sharp_bound_of_compact_absorbing hb hk hC
      intro D hDC hDΩ t ht
      obtain ⟨V, hV, hbound⟩ := ht
      have hDn := hV.domain_nonempty hk
      exact ((polya_at_iff (hshape D hDC).1 (hshape D hDC).2 hDn hk).mp
        (h D hDC hDn k hk)).2 t ⟨V, hV, hbound⟩

end Polya
