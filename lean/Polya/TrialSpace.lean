import Polya.Localization
import Polya.IntegratedAVP
import Mathlib.Analysis.Calculus.BumpFunction.FiniteDimension
import Mathlib.Analysis.Normed.Module.FiniteDimension
import Mathlib.MeasureTheory.Function.L2Space

/-!
# Nonempty trial spaces for the original Pólya statement

This file uses the unchanged definitions in Polya.Statement. It proves that
every nonempty open domain has smooth trial spaces of every finite dimension,
and that every such trial space has a finite Rayleigh bound. Thus the original
real infimum is over a nonempty set in the intended domain class.

For positive dimension, a mass-one maximizing test function exists. This gives
an equivalence between the two original conjectural propositions without
assuming either of them.

The proof uses genuine compactly supported smooth bumps and genuine Bochner
L² spaces. In particular, it retains all linear combinations and cross terms.
The local norm on a trial space is pulled back from its injective L² map.
Nothing here identifies the smooth-core min–max with an independently defined
Friedrichs spectrum or proves the conjectural sharp coefficient.
-/

noncomputable section

open MeasureTheory
open scoped ContDiff Topology

namespace Polya

theorem isTestFunction_zero (Ω : Set Plane) : IsTestFunction Ω 0 := by
  refine ⟨fun _ => contDiff_const, ?_, ?_⟩ <;> simp [HasCompactSupport, tsupport]

theorem IsTestFunction.add {Ω : Set Plane} {u v : Plane → ℝ}
    (hu : IsTestFunction Ω u) (hv : IsTestFunction Ω v) :
    IsTestFunction Ω (u + v) :=
  ⟨fun n => (hu.1 n).add (hv.1 n), hu.2.1.add hv.2.1,
    (tsupport_add u v).trans (Set.union_subset hu.2.2 hv.2.2)⟩

theorem IsTestFunction.smul {Ω : Set Plane} {u : Plane → ℝ}
    (hu : IsTestFunction Ω u) (a : ℝ) : IsTestFunction Ω (a • u) := by
  refine ⟨fun n => (hu.1 n).const_smul a, ?_, ?_⟩
  · exact hu.2.1.smul_left
  · exact (tsupport_smul_subset_right (fun _ : Plane => a) u).trans hu.2.2

/-- Smooth bumps interpolate arbitrary data at finitely many distinct points. -/
theorem exists_testFunctions_interpolating {Ω : Set Plane} (ho : IsOpen Ω)
    {k : ℕ} (p : Fin k → Plane) (hp : Function.Injective p) (hpΩ : ∀ i, p i ∈ Ω) :
    ∃ f : Fin k → Plane → ℝ, (∀ i, IsTestFunction Ω (f i)) ∧
      ∀ i j, f i (p j) = if i = j then 1 else 0 := by
  classical
  have hex (i : Fin k) : ∃ f : Plane → ℝ, IsTestFunction Ω f ∧
      ∀ j, f (p j) = if i = j then 1 else 0 := by
    let s : Set Plane := Ω \ (p '' ({i}ᶜ : Set (Fin k)))
    have hs : IsOpen s :=
      ho.sdiff ((Set.toFinite ({i}ᶜ : Set (Fin k))).image p).isClosed
    have hpi : p i ∈ s := by
      refine ⟨hpΩ i, ?_⟩
      rintro ⟨j, hj, hij⟩
      exact hj (hp hij)
    obtain ⟨f, hfsub, hfc, hfd, _, hfi⟩ :=
      exists_contDiff_tsupport_subset (n := (⊤ : ℕ∞)) (hs.mem_nhds hpi)
    refine ⟨f, ⟨fun n => hfd.of_le (by
      exact_mod_cast (le_top : (n : ℕ∞) ≤ ⊤)), hfc,
      hfsub.trans Set.diff_subset⟩, ?_⟩
    intro j
    by_cases hij : i = j
    · subst j
      simpa using hfi
    · rw [if_neg hij]
      by_contra hfj
      have hnot := (hfsub (subset_tsupport f hfj)).2
      exact hnot ⟨j, by simpa using Ne.symm hij, rfl⟩
  choose f hf heval using hex
  exact ⟨f, hf, heval⟩

theorem exists_trialSpace {Ω : Set Plane} (ho : IsOpen Ω) (hne : Ω.Nonempty)
    (k : ℕ) : ∃ V : Submodule ℝ (Plane → ℝ), IsTrialSpace Ω k V := by
  classical
  obtain ⟨x, hx⟩ := hne
  have hinf : Ω.Infinite := infinite_of_mem_nhds x (ho.mem_nhds hx)
  letI : Infinite Ω := hinf.to_subtype
  let p : Fin k → Plane := fun i => (Infinite.natEmbedding Ω i.val).val
  have hp : Function.Injective p := by
    intro i j hij
    apply Fin.ext
    exact (Infinite.natEmbedding Ω).injective (Subtype.ext hij)
  obtain ⟨f, hf, heval⟩ := exists_testFunctions_interpolating ho p hp
    (fun i => (Infinite.natEmbedding Ω i.val).property)
  have hli : LinearIndependent ℝ f := by
    apply Fintype.linearIndependent_iff.mpr
    intro c hc i
    have hci := congrFun hc (p i)
    simpa [Finset.sum_apply, Pi.smul_apply, heval, smul_eq_mul] using hci
  let V := Submodule.span ℝ (Set.range f)
  refine ⟨V, ?_, ?_, ?_⟩
  · exact Module.Finite.span_of_finite ℝ (Set.finite_range f)
  · simpa using finrank_span_eq_card hli
  · intro u hu
    induction hu using Submodule.span_induction with
    | mem u hu =>
        obtain ⟨i, rfl⟩ := hu
        exact hf i
    | zero => exact isTestFunction_zero Ω
    | add u v hu hv ihu ihv => exact ihu.add ihv
    | smul a u hu ihu => exact ihu.smul a

theorem IsTestFunction.memLp_two {Ω : Set Plane} {u : Plane → ℝ}
    (hu : IsTestFunction Ω u) : MemLp u 2 volume :=
  (memLp_two_iff_integrable_sq hu.continuous.aestronglyMeasurable).mpr hu.mass_integrable

theorem IsTestFunction.fderiv_memLp_two {Ω : Set Plane} {u : Plane → ℝ}
    (hu : IsTestFunction Ω u) : MemLp (fderiv ℝ u) 2 volume :=
  (memLp_two_iff_integrable_sq_norm
    ((hu.1 1).continuous_fderiv (by norm_num)).aestronglyMeasurable).mpr hu.energy_integrable

def IsTrialSpace.toL2 {Ω : Set Plane} {k : ℕ} {V : Submodule ℝ (Plane → ℝ)}
    (hV : IsTrialSpace Ω k V) : V →ₗ[ℝ] Lp ℝ 2 (volume : Measure Plane) where
  toFun u := (hV.2.2 u u.property).memLp_two.toLp u
  map_add' _ _ := rfl
  map_smul' _ _ := rfl

theorem IsTrialSpace.toL2_injective {Ω : Set Plane} {k : ℕ}
    {V : Submodule ℝ (Plane → ℝ)} (hV : IsTrialSpace Ω k V) :
    Function.Injective hV.toL2 := by
  intro u v huv
  apply Subtype.ext
  exact Measure.eq_of_ae_eq ((MemLp.toLp_eq_toLp_iff
    (hV.2.2 u u.property).memLp_two (hV.2.2 v v.property).memLp_two).mp huv)
    (hV.2.2 u u.property).continuous (hV.2.2 v v.property).continuous

def IsTrialSpace.derivativeToL2 {Ω : Set Plane} {k : ℕ}
    {V : Submodule ℝ (Plane → ℝ)} (hV : IsTrialSpace Ω k V) :
    V →ₗ[ℝ] Lp (Plane →L[ℝ] ℝ) 2 (volume : Measure Plane) where
  toFun u := (hV.2.2 u u.property).fderiv_memLp_two.toLp (fderiv ℝ u)
  map_add' u v := by
    have hu := ((hV.2.2 u u.property).1 1).differentiable (by norm_num)
    have hv := ((hV.2.2 v v.property).1 1).differentiable (by norm_num)
    rw [← MemLp.toLp_add]
    apply MemLp.toLp_congr
    exact Filter.Eventually.of_forall (fun x => fderiv_add (hu x) (hv x))
  map_smul' a u := by
    have hu := ((hV.2.2 u u.property).1 1).differentiable (by norm_num)
    rw [← MemLp.toLp_const_smul]
    apply MemLp.toLp_congr
    exact Filter.Eventually.of_forall (fun x => fderiv_const_smul (hu x) a)

theorem IsTrialSpace.mass_eq_norm_toL2_sq {Ω : Set Plane} {k : ℕ}
    {V : Submodule ℝ (Plane → ℝ)} (hV : IsTrialSpace Ω k V) (u : V) :
    mass u = ‖hV.toL2 u‖ ^ 2 := by
  simpa [mass, IsTrialSpace.toL2, Real.norm_eq_abs, sq_abs] using
    (IntegratedAVP.norm_toLp_two_sq (u : Plane → ℝ)
      (hV.2.2 u u.property).memLp_two).symm

theorem IsTrialSpace.energy_eq_norm_derivativeToL2_sq {Ω : Set Plane} {k : ℕ}
    {V : Submodule ℝ (Plane → ℝ)} (hV : IsTrialSpace Ω k V) (u : V) :
    dirichletEnergy u = ‖hV.derivativeToL2 u‖ ^ 2 := by
  exact (IntegratedAVP.norm_toLp_two_sq (fderiv ℝ (u : Plane → ℝ))
    (hV.2.2 u u.property).fderiv_memLp_two).symm

/-- Every actual finite-dimensional trial space has a finite Rayleigh bound. -/
theorem IsTrialSpace.exists_rayleigh_bound {Ω : Set Plane} {k : ℕ}
    {V : Submodule ℝ (Plane → ℝ)} (hV : IsTrialSpace Ω k V) :
    ∃ t : ℝ, ∀ u ∈ V, dirichletEnergy u ≤ t * mass u := by
  letI : FiniteDimensional ℝ V := hV.1
  letI : NormedAddCommGroup V :=
    NormedAddCommGroup.induced V (Lp ℝ 2 (volume : Measure Plane))
      hV.toL2.toAddMonoidHom hV.toL2_injective
  letI : TopologicalSpace V :=
    (inferInstance : PseudoMetricSpace V).toUniformSpace.toTopologicalSpace
  letI : NormedSpace ℝ V :=
    NormedSpace.induced ℝ V (Lp ℝ 2 (volume : Measure Plane)) hV.toL2
  let F : V →L[ℝ] Lp (Plane →L[ℝ] ℝ) 2 (volume : Measure Plane) :=
    hV.derivativeToL2.toContinuousLinearMap
  refine ⟨‖F‖ ^ 2, ?_⟩
  intro u hu
  let v : V := ⟨u, hu⟩
  have hn : ‖v‖ = ‖hV.toL2 v‖ := rfl
  have he := hV.energy_eq_norm_derivativeToL2_sq v
  have hm := hV.mass_eq_norm_toL2_sq v
  have hb := F.le_opNorm v
  have hb2 := sq_le_sq₀ (norm_nonneg (F v))
    (mul_nonneg (norm_nonneg F) (norm_nonneg v)) |>.mpr hb
  simpa only [F, LinearMap.coe_toContinuousLinearMap', mul_pow, hn, ← he, ← hm] using hb2

/-- The real infimum in the original statement is taken over a nonempty set.
No boundedness assumption, positive-rank assumption, or spectral theorem is needed. -/
theorem rayleighUpperBounds_nonempty {Ω : Set Plane} (ho : IsOpen Ω)
    (hne : Ω.Nonempty) (k : ℕ) : (rayleighUpperBounds Ω k).Nonempty := by
  obtain ⟨V, hV⟩ := exists_trialSpace ho hne k
  obtain ⟨t, ht⟩ := hV.exists_rayleigh_bound
  exact ⟨t, V, hV, ht⟩

/-- On a positive-dimensional trial space the maximal Rayleigh quotient is
attained, by an actual test function normalized to mass one. -/
theorem IsTrialSpace.exists_rayleigh_max {Ω : Set Plane} {k : ℕ}
    {V : Submodule ℝ (Plane → ℝ)} (hV : IsTrialSpace Ω k V) (hk : 1 ≤ k) :
    ∃ u : Plane → ℝ, u ∈ V ∧ u ≠ 0 ∧ mass u = 1 ∧
      ∀ v ∈ V, dirichletEnergy v ≤ dirichletEnergy u * mass v := by
  letI : FiniteDimensional ℝ V := hV.1
  letI : NormedAddCommGroup V :=
    NormedAddCommGroup.induced V (Lp ℝ 2 (volume : Measure Plane))
      hV.toL2.toAddMonoidHom hV.toL2_injective
  letI : TopologicalSpace V :=
    (inferInstance : PseudoMetricSpace V).toUniformSpace.toTopologicalSpace
  letI : NormedSpace ℝ V :=
    NormedSpace.induced ℝ V (Lp ℝ 2 (volume : Measure Plane)) hV.toL2
  have hp : 0 < Module.finrank ℝ V := hV.2.1 ▸ hk
  letI : Nontrivial V := Module.nontrivial_of_finrank_pos hp
  let F : V →L[ℝ] Lp (Plane →L[ℝ] ℝ) 2 (volume : Measure Plane) :=
    hV.derivativeToL2.toContinuousLinearMap
  obtain ⟨u, hu, hmax⟩ := (isCompact_sphere (0 : V) 1).exists_isMaxOn
    (NormedSpace.sphere_nonempty.mpr zero_le_one) F.continuous.norm.continuousOn
  have hun : ‖u‖ = 1 := by simpa [Metric.mem_sphere, dist_zero_right] using hu
  have hFu : ‖F‖ ≤ ‖F u‖ := ContinuousLinearMap.opNorm_le_of_unit_norm
    (norm_nonneg _) (fun v hv => hmax (by simpa [Metric.mem_sphere, dist_zero_right] using hv))
  refine ⟨u, u.property, ?_, ?_, ?_⟩
  · intro he
    have he' : u = 0 := Subtype.ext he
    simp [he'] at hun
  · rw [hV.mass_eq_norm_toL2_sq]
    change ‖u‖ ^ 2 = 1
    rw [hun]
    norm_num
  · intro v hv
    let w : V := ⟨v, hv⟩
    have hb : ‖F w‖ ≤ ‖F u‖ * ‖w‖ := (F.le_opNorm w).trans
      (mul_le_mul_of_nonneg_right hFu (norm_nonneg w))
    have hs := (sq_le_sq₀ (norm_nonneg (F w))
      (mul_nonneg (norm_nonneg (F u)) (norm_nonneg w))).mpr hb
    rw [mul_pow] at hs
    change ‖hV.derivativeToL2 w‖ ^ 2 ≤
      ‖hV.derivativeToL2 u‖ ^ 2 * ‖hV.toL2 w‖ ^ 2 at hs
    simpa only [← hV.energy_eq_norm_derivativeToL2_sq,
      ← hV.mass_eq_norm_toL2_sq] using hs

/-- Equivalence of the two unchanged propositions in the original statement.
This proves a foundational equivalence, not either conjectural proposition. -/
theorem planarDirichletPolya_iff_variational :
    PlanarDirichletPolya ↔ PlanarDirichletPolyaVariational := by
  constructor
  · intro h Ω ho hb hne k hk V hV
    obtain ⟨u, hu, hune, hm, hbound⟩ := hV.exists_rayleigh_max hk
    have ht : dirichletEnergy u ∈ rayleighUpperBounds Ω k := ⟨V, hV, hbound⟩
    have hineq := (h Ω ho hb hne k hk).trans
      (csInf_le (rayleighUpperBounds_bddBelow hk) ht)
    have hA := area_pos ho hb hne
    refine ⟨u, hu, hune, ?_⟩
    have hi := (div_le_iff₀ hA).mp hineq
    simpa only [hm, mul_one, mul_comm (dirichletEnergy u) (area Ω)] using hi
  · intro h Ω ho hb hne k hk
    apply le_csInf (rayleighUpperBounds_nonempty ho hne k)
    rintro t ⟨V, hV, ht⟩
    obtain ⟨u, hu, hune, hineq⟩ := h Ω ho hb hne k hk V hV
    have hm := (hV.2.2 u hu).mass_pos hune
    have hA := area_pos ho hb hne
    have ht' := mul_le_mul_of_nonneg_left (ht u hu) hA.le
    have hprod : (4 * Real.pi * (k : ℝ)) * mass u ≤
        (area Ω * t) * mass u := by
      calc
        _ ≤ area Ω * dirichletEnergy u := hineq
        _ ≤ area Ω * (t * mass u) := ht'
        _ = _ := by ring
    have hc := (mul_le_mul_iff_left₀ hm).mp hprod
    exact (div_le_iff₀ hA).mpr (by simpa [mul_comm] using hc)

theorem dirichletEigenvalue_antitone_of_isOpen {Ω D : Set Plane} {k : ℕ}
    (hD : IsOpen D) (hne : D.Nonempty) (hk : 1 ≤ k) (hsub : D ⊆ Ω) :
    dirichletEigenvalue Ω k ≤ dirichletEigenvalue D k :=
  dirichletEigenvalue_antitone hk hsub (rayleighUpperBounds_nonempty hD hne k)

/-- The sharp certificate formulation now needs no separate nonemptiness assumption. -/
theorem polya_at_iff_rayleigh_bound {Ω : Set Plane} (ho : IsOpen Ω)
    (hb : Bornology.IsBounded Ω) (hne : Ω.Nonempty) {k : ℕ} (hk : 1 ≤ k) :
    4 * Real.pi * (k : ℝ) / area Ω ≤ dirichletEigenvalue Ω k ↔
      ∀ t ∈ rayleighUpperBounds Ω k, 4 * Real.pi * (k : ℝ) ≤ area Ω * t := by
  rw [polya_at_iff ho hb hne hk]
  exact and_iff_right (rayleighUpperBounds_nonempty ho hne k)

end Polya
