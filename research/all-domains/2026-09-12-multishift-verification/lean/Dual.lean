import Mathlib.MeasureTheory.Measure.Lebesgue.Integral
import Mathlib.MeasureTheory.Integral.IntervalIntegral.Basic
import Mathlib.Analysis.SpecialFunctions.Sqrt
import Mathlib.Tactic

/-!
# Multi-shift integral duality

Actual Lebesgue-integral lemmas for the radial multi-shift proof. The functions
and their caps are explicit hypotheses; no integrated counting budget is an
assumption. The operator/Fourier origin of the caps and the finite certificate
are separate from this module.
-/

noncomputable section

open MeasureTheory Set
open scoped BigOperators Topology

namespace Polya.MultishiftDual

/-- Translation on a Lebesgue half-line, including the endpoint shift. -/
theorem integral_Ioi_translate (f : ℝ → ℝ) (a b : ℝ) :
    (∫ x in Ioi b, f (x + a)) = ∫ x in Ioi (b + a), f x := by
  have A : MeasurableEmbedding (fun x : ℝ => x + a) :=
    (Homeomorph.addRight a).isClosedEmbedding.measurableEmbedding
  have hp : (fun x : ℝ => x + a) ⁻¹' Ioi (b + a) = Ioi b := by
    ext x
    simp only [mem_preimage, mem_Ioi, add_lt_add_iff_right]
  have hh := A.setIntegral_map (μ := volume) f (Ioi (b + a))
  rw [map_add_right_eq_self, hp] at hh
  exact hh.symm

/-- The exact two-preimage folding identity. The four hypotheses concern
explicit integrands, not the integral equality or any counting budget. -/
theorem integral_fold (h f : ℝ → ℝ) (a : ℝ) (ha : 0 ≤ a)
    (hm : IntegrableOn (fun r => h r * f |r - a|) (Ioi 0))
    (hp : IntegrableOn (fun r => h r * f (r + a)) (Ioi 0))
    (hu : IntegrableOn (fun q => h (q + a) * f q) (Ioi 0))
    (hv : IntegrableOn (fun q => h |q - a| * f q) (Ioi 0)) :
    (∫ r in Ioi 0, h r * (f |r - a| + f (r + a))) =
      ∫ q in Ioi 0, (h (q + a) + h |q - a|) * f q := by
  have hm_tail := hm.mono_set (Ioi_subset_Ioi ha)
  have hv_tail := hv.mono_set (Ioi_subset_Ioi ha)
  have hlo : (∫ r in (0 : ℝ)..a, h r * f |r - a|) =
      ∫ q in (0 : ℝ)..a, h (a - q) * f q := by
    calc
      _ = ∫ r in (0 : ℝ)..a, h r * f (a - r) := by
        rw [intervalIntegral.integral_of_le ha, intervalIntegral.integral_of_le ha]
        apply setIntegral_congr_fun measurableSet_Ioc
        intro r hr
        dsimp only
        rw [abs_of_nonpos (sub_nonpos.mpr hr.2)]
        congr 2
        ring
      _ = _ := by
        have hh := intervalIntegral.integral_comp_sub_left
          (a := (0 : ℝ)) (b := a) (fun r => h r * f (a - r)) a
        simpa only [sub_self, sub_zero, sub_sub_cancel] using hh.symm
  have hhi : (∫ r in Ioi a, h r * f |r - a|) =
      ∫ q in Ioi 0, h (q + a) * f q := by
    calc
      _ = ∫ r in Ioi a, h r * f (r - a) := by
        apply setIntegral_congr_fun measurableSet_Ioi
        intro r hr
        dsimp only
        rw [abs_of_nonneg (sub_nonneg.mpr hr.le)]
      _ = _ := by
        simpa only [zero_add, add_sub_cancel_right] using
          (integral_Ioi_translate (fun r => h r * f (r - a)) a 0).symm
  have hlo' : (∫ q in (0 : ℝ)..a, h |q - a| * f q) =
      ∫ q in (0 : ℝ)..a, h (a - q) * f q := by
    rw [intervalIntegral.integral_of_le ha, intervalIntegral.integral_of_le ha]
    apply setIntegral_congr_fun measurableSet_Ioc
    intro q hq
    dsimp only
    rw [abs_of_nonpos (sub_nonpos.mpr hq.2)]
    congr 2
    ring
  have hhi' : (∫ q in Ioi a, h |q - a| * f q) =
      ∫ r in Ioi 0, h r * f (r + a) := by
    calc
      _ = ∫ q in Ioi a, h (q - a) * f q := by
        apply setIntegral_congr_fun measurableSet_Ioi
        intro q hq
        dsimp only
        rw [abs_of_nonneg (sub_nonneg.mpr hq.le)]
      _ = _ := by
        simpa only [zero_add, add_sub_cancel_right] using
          (integral_Ioi_translate (fun q => h (q - a) * f q) a 0).symm
  have hs := intervalIntegral.integral_interval_add_Ioi hm hm_tail
  have ht := intervalIntegral.integral_interval_add_Ioi hv hv_tail
  rw [hlo, hhi] at hs
  rw [hlo', hhi'] at ht
  simp_rw [mul_add, add_mul]
  rw [integral_add hm hp, integral_add hu hv]
  linarith

/-- The polynomial factor in the shifted cap. -/
def hWeight (t : ℝ) (W : ℝ → ℝ) (r : ℝ) : ℝ := r * (r ^ 2 + t) * W r

/-- The two-preimage kernel. In the spectral application `a = sqrt (s² + t)`. -/
def kernel (t : ℝ) (W : ℝ → ℝ) (a q : ℝ) : ℝ :=
  (hWeight t W (q + a) + hWeight t W |q - a|) / (2 * q * a ^ 2)

/-- One spectral coordinate of the shifted Fourier cap. -/
def shifted (t a : ℝ) (f : ℝ → ℝ) (r : ℝ) : ℝ :=
  (r ^ 2 + t) * (f |r - a| + f (r + a)) / (2 * a ^ 2)

/-- These are explicit integrability hypotheses for the four terms of the
folding substitution. They hold in the intended continuous compactly supported
weighted application. Their verification from support is outside this structure. -/
structure FoldIntegrable (t : ℝ) (W : ℝ → ℝ) (a : ℝ) (f : ℝ → ℝ) : Prop where
  minus : IntegrableOn (fun r => hWeight t W r * f |r - a|) (Ioi 0)
  plus : IntegrableOn (fun r => hWeight t W r * f (r + a)) (Ioi 0)
  upper : IntegrableOn (fun q => hWeight t W (q + a) * f q) (Ioi 0)
  folded : IntegrableOn (fun q => hWeight t W |q - a| * f q) (Ioi 0)

/-- A continuous function vanishing above a finite endpoint is integrable
on the positive half-line. No assumption is made on its negative tail. -/
theorem integrableOn_Ioi_of_continuous_zero_tail (g : ℝ → ℝ) (hg : Continuous g)
    (R : ℝ) (hzero : ∀ x > R, g x = 0) : IntegrableOn g (Ioi 0) := by
  let B := max R 0
  have hB : 0 ≤ B := le_max_right _ _
  have hlow : IntegrableOn g (Ioc 0 B) :=
    hg.integrableOn_Icc.mono_set Ioc_subset_Icc_self
  have htail : IntegrableOn g (Ioi B) := by
    change Integrable g (volume.restrict (Ioi B))
    have hz : Integrable (fun _ : ℝ => (0 : ℝ)) (volume.restrict (Ioi B)) := by simp
    apply hz.congr
    filter_upwards [ae_restrict_mem measurableSet_Ioi] with x hx
    exact (hzero x (lt_of_le_of_lt (le_max_left R 0) hx)).symm
  have hu := hlow.union htail
  rwa [Ioc_union_Ioi_eq_Ioi hB] at hu

/-- Continuous profiles and continuous weights vanishing above a finite
endpoint imply all four folding integrability conditions. In the certificate
application the endpoint is 3. -/
theorem foldIntegrable_of_continuous_zero_tail (t a R : ℝ) (W f : ℝ → ℝ)
    (hW : Continuous W) (hf : Continuous f) (hzero : ∀ r > R, W r = 0) :
    FoldIntegrable t W a f := by
  have hh : Continuous (hWeight t W) := by unfold hWeight; fun_prop
  refine ⟨?_, ?_, ?_, ?_⟩
  · apply integrableOn_Ioi_of_continuous_zero_tail _ (by fun_prop) R
    intro r hr
    simp [hWeight, hzero r hr]
  · apply integrableOn_Ioi_of_continuous_zero_tail _ (by fun_prop) R
    intro r hr
    simp [hWeight, hzero r hr]
  · apply integrableOn_Ioi_of_continuous_zero_tail _ (by fun_prop) (R + |a|)
    intro q hq
    have hr : R < q + a := by linarith [neg_le_abs a]
    simp [hWeight, hzero (q + a) hr]
  · apply integrableOn_Ioi_of_continuous_zero_tail _ (by fun_prop) (R + |a|)
    intro q hq
    have hr : R < |q - a| := by linarith [le_abs_self a, le_abs_self (q - a)]
    simp [hWeight, hzero |q - a| hr]

theorem weighted_kernel_eq (t a q : ℝ) (W f : ℝ → ℝ) (ha : a ≠ 0)
    (hq : q ≠ 0) :
    (2 * q * f q) * kernel t W a q =
      ((hWeight t W (q + a) + hWeight t W |q - a|) * f q) / a ^ 2 := by
  unfold kernel
  field_simp

theorem weighted_shifted_eq (t a r : ℝ) (W f : ℝ → ℝ) :
    (2 * r * W r) * shifted t a f r =
      (hWeight t W r * (f |r - a| + f (r + a))) / a ^ 2 := by
  unfold shifted hWeight
  ring

theorem integrable_weighted_kernel (t a : ℝ) (W f : ℝ → ℝ) (ha : 0 < a)
    (hi : FoldIntegrable t W a f) :
    IntegrableOn (fun q => (2 * q * f q) * kernel t W a q) (Ioi 0) := by
  have hh := (hi.upper.add hi.folded).div_const (a ^ 2)
  apply hh.congr
  filter_upwards [ae_restrict_mem measurableSet_Ioi] with q hq
  dsimp only [Pi.add_apply]
  rw [weighted_kernel_eq t a q W f (ne_of_gt ha) (ne_of_gt hq)]
  congr 1
  ring

theorem integrable_weighted_shifted (t a : ℝ) (W f : ℝ → ℝ)
    (hi : FoldIntegrable t W a f) :
    IntegrableOn (fun r => (2 * r * W r) * shifted t a f r) (Ioi 0) := by
  have hh := (hi.minus.add hi.plus).div_const (a ^ 2)
  apply hh.congr
  filter_upwards [] with r
  dsimp only [Pi.add_apply]
  rw [weighted_shifted_eq]
  congr 1
  ring

/-- The integral transport is proved from the folding identity, including the
radial density and every denominator. It is not an assumed budget relation. -/
theorem integral_weighted_kernel (t a : ℝ) (W f : ℝ → ℝ) (ha : 0 < a)
    (hi : FoldIntegrable t W a f) :
    (∫ q in Ioi 0, (2 * q * f q) * kernel t W a q) =
      ∫ r in Ioi 0, (2 * r * W r) * shifted t a f r := by
  calc
    _ = (∫ q in Ioi 0,
        (hWeight t W (q + a) + hWeight t W |q - a|) * f q) / a ^ 2 := by
      rw [← integral_div]
      apply setIntegral_congr_fun measurableSet_Ioi
      intro q hq
      exact weighted_kernel_eq t a q W f (ne_of_gt ha) (ne_of_gt hq)
    _ = (∫ r in Ioi 0, hWeight t W r * (f |r - a| + f (r + a))) / a ^ 2 := by
      rw [integral_fold (hWeight t W) f a ha.le hi.minus hi.plus hi.upper hi.folded]
    _ = _ := by
      rw [← integral_div]
      apply setIntegral_congr_fun measurableSet_Ioi
      intro r hr
      exact (weighted_shifted_eq t a r W f).symm

section FiniteDual

variable {α ι κ : Type*} [MeasurableSpace α] {ν : Measure α}

/-- Finite weighted weak duality on an arbitrary measure space. Both budgets
are derived by integrating pointwise cap inequalities. The only transport
hypothesis is a coordinatewise integral identity, supplied in the concrete
radial theorem by `integral_weighted_kernel`. -/
theorem finite_weighted_dual (J : Finset ι) (T : Finset κ)
    (p e : ι → α → ℝ) (V costV : α → ℝ)
    (K g : κ → ι → α → ℝ) (W : κ → α → ℝ)
    (s μ : ι → ℝ) (ρ M : ℝ)
    (hp : ∀ j ∈ J, Integrable (p j) ν)
    (he : ∀ j ∈ J, Integrable (e j) ν)
    (hV : Integrable costV ν) (hW : ∀ t ∈ T, Integrable (W t) ν)
    (hpV : ∀ j ∈ J, Integrable (fun x => p j x * V x) ν)
    (hpK : ∀ t ∈ T, ∀ j ∈ J, Integrable (fun x => p j x * K t j x) ν)
    (hWg : ∀ t ∈ T, ∀ j ∈ J, Integrable (fun x => W t x * g t j x) ν)
    (hmass : ∀ j ∈ J, (∫ x, p j x ∂ν) = M)
    (henergy : ∀ j ∈ J, (∫ x, e j x ∂ν) = s j ^ 2 * M)
    (hdual : ∀ j ∈ J, ∀ᵐ x ∂ν,
      ρ * p j x + μ j * (s j ^ 2 * p j x - e j x) ≤
        p j x * V x + ∑ t ∈ T, p j x * K t j x)
    (hcapV : ∀ᵐ x ∂ν, (∑ j ∈ J, p j x * V x) ≤ costV x)
    (hcapW : ∀ t ∈ T, ∀ᵐ x ∂ν, (∑ j ∈ J, W t x * g t j x) ≤ W t x)
    (htransport : ∀ t ∈ T, ∀ j ∈ J,
      (∫ x, p j x * K t j x ∂ν) = ∫ x, W t x * g t j x ∂ν) :
    (ρ * M * (J.card : ℝ) ≤ (∫ x, costV x ∂ν) + ∑ t ∈ T, ∫ x, W t x ∂ν) ∧
    (ρ * M * (J.card : ℝ) ≤ (∑ j ∈ J, ∫ x, p j x * V x ∂ν) +
      ∑ t ∈ T, ∫ x, W t x ∂ν) := by
  have hlower : ∀ j ∈ J,
      ρ * M ≤ (∫ x, p j x * V x ∂ν) + ∑ t ∈ T, ∫ x, p j x * K t j x ∂ν := by
    intro j hj
    have hcenter : Integrable (fun x => s j ^ 2 * p j x - e j x) ν :=
      ((hp j hj).const_mul (s j ^ 2)).sub (he j hj)
    have hmu : Integrable (fun x => μ j * (s j ^ 2 * p j x - e j x)) ν :=
      hcenter.const_mul (μ j)
    have hlo := ((hp j hj).const_mul ρ).add hmu
    have hhi := (hpV j hj).add (integrable_finset_sum T (fun t ht => hpK t ht j hj))
    have hm := integral_mono_ae hlo hhi (hdual j hj)
    simp only [Pi.add_apply] at hm
    rw [integral_add ((hp j hj).const_mul ρ) hmu,
      integral_const_mul, integral_const_mul,
      integral_sub ((hp j hj).const_mul (s j ^ 2)) (he j hj),
      integral_const_mul, hmass j hj, henergy j hj,
      integral_add (hpV j hj) (integrable_finset_sum T (fun t ht => hpK t ht j hj)),
      integral_finset_sum T (fun t ht => hpK t ht j hj)] at hm
    simpa using hm
  have hupperV : (∑ j ∈ J, ∫ x, p j x * V x ∂ν) ≤ ∫ x, costV x ∂ν := by
    rw [← integral_finset_sum J hpV]
    exact integral_mono_ae (integrable_finset_sum J hpV) hV hcapV
  have hupperW : ∀ t ∈ T,
      (∑ j ∈ J, ∫ x, p j x * K t j x ∂ν) ≤ ∫ x, W t x ∂ν := by
    intro t ht
    calc
      _ = ∑ j ∈ J, ∫ x, W t x * g t j x ∂ν :=
        Finset.sum_congr rfl (fun j hj => htransport t ht j hj)
      _ = ∫ x, ∑ j ∈ J, W t x * g t j x ∂ν :=
        (integral_finset_sum J (fun j hj => hWg t ht j hj)).symm
      _ ≤ _ := integral_mono_ae (integrable_finset_sum J (fun j hj => hWg t ht j hj))
        (hW t ht) (hcapW t ht)
  have hbudget : ρ * M * (J.card : ℝ) ≤
      (∑ j ∈ J, ∫ x, p j x * V x ∂ν) + ∑ t ∈ T, ∫ x, W t x ∂ν := by
    calc
      ρ * M * (J.card : ℝ) = ∑ j ∈ J, ρ * M := by simp [mul_comm]
      _ ≤ ∑ j ∈ J, ((∫ x, p j x * V x ∂ν) +
          ∑ t ∈ T, ∫ x, p j x * K t j x ∂ν) := Finset.sum_le_sum hlower
      _ = (∑ j ∈ J, ∫ x, p j x * V x ∂ν) +
          ∑ t ∈ T, ∑ j ∈ J, ∫ x, p j x * K t j x ∂ν := by
        rw [Finset.sum_add_distrib, Finset.sum_comm]
      _ ≤ _ := add_le_add le_rfl (Finset.sum_le_sum hupperW)
  exact ⟨hbudget.trans (add_le_add hupperV le_rfl), hbudget⟩

end FiniteDual

/-- The actual positive spectral shift. -/
def radius (s t : ℝ) : ℝ := Real.sqrt (s ^ 2 + t)

theorem radius_pos {s t : ℝ} (hs : 0 < s) (ht : 0 ≤ t) : 0 < radius s t := by
  exact Real.sqrt_pos.mpr (add_pos_of_pos_of_nonneg (sq_pos_of_pos hs) ht)

theorem radius_sq {s t : ℝ} (ht : 0 ≤ t) : radius s t ^ 2 = s ^ 2 + t :=
  Real.sq_sqrt (add_nonneg (sq_nonneg s) ht)

/-- The full finite radial dual bound. The assumptions are the pointwise
ordinary cap, the pointwise shifted caps, the scalar dual inequality and exact
individual mass/kinetic moments. Folding and every integrated cap budget are
proved in this module. `FoldIntegrable` and `hpV` expose the analytic
integrability obligations, instead of silently using undefined Bochner integrals.
-/
theorem radial_multishift_dual {ι κ : Type*} (J : Finset ι) (T : Finset κ)
    (f : ι → ℝ → ℝ) (s μ : ι → ℝ) (τ : κ → ℝ)
    (V : ℝ → ℝ) (W : κ → ℝ → ℝ) (ρ Q : ℝ)
    (hs : ∀ j ∈ J, 0 < s j) (hτ : ∀ t ∈ T, 0 ≤ τ t)
    (hf0 : ∀ j ∈ J, ∀ q > 0, 0 ≤ f j q)
    (hV0 : ∀ q > 0, 0 ≤ V q) (hW0 : ∀ t ∈ T, ∀ q > 0, 0 ≤ W t q)
    (hp : ∀ j ∈ J, IntegrableOn (fun q => 2 * q * f j q) (Ioi 0))
    (he : ∀ j ∈ J, IntegrableOn (fun q => 2 * q ^ 3 * f j q) (Ioi 0))
    (hV : IntegrableOn (fun q => 2 * q * V q) (Ioi 0))
    (hW : ∀ t ∈ T, IntegrableOn (fun q => 2 * q * W t q) (Ioi 0))
    (hpV : ∀ j ∈ J, IntegrableOn (fun q => (2 * q * f j q) * V q) (Ioi 0))
    (hfold : ∀ t ∈ T, ∀ j ∈ J,
      FoldIntegrable (τ t) (W t) (radius (s j) (τ t)) (f j))
    (hmass : ∀ j ∈ J, (∫ q in Ioi 0, 2 * q * f j q) = Q⁻¹)
    (henergy : ∀ j ∈ J, (∫ q in Ioi 0, 2 * q ^ 3 * f j q) = s j ^ 2 * Q⁻¹)
    (hordinary : ∀ q > 0, (∑ j ∈ J, f j q) ≤ 1)
    (hshift : ∀ t ∈ T, ∀ q > 0,
      (∑ j ∈ J, shifted (τ t) (radius (s j) (τ t)) (f j) q) ≤ 1)
    (hdual : ∀ j ∈ J, ∀ q > 0,
      ρ + μ j * (s j ^ 2 - q ^ 2) ≤
        V q + ∑ t ∈ T, kernel (τ t) (W t) (radius (s j) (τ t)) q) :
    (ρ * (J.card : ℝ) / Q ≤
      (∫ q in Ioi 0, 2 * q * V q) + ∑ t ∈ T, ∫ q in Ioi 0, 2 * q * W t q) ∧
    (ρ * (J.card : ℝ) / Q +
      ((∫ q in Ioi 0, 2 * q * V q) - ∑ j ∈ J, ∫ q in Ioi 0, (2 * q * f j q) * V q) ≤
      (∫ q in Ioi 0, 2 * q * V q) + ∑ t ∈ T, ∫ q in Ioi 0, 2 * q * W t q) := by
  have hK : ∀ t ∈ T, ∀ j ∈ J, IntegrableOn
      (fun q => (2 * q * f j q) * kernel (τ t) (W t) (radius (s j) (τ t)) q)
      (Ioi 0) := by
    intro t ht j hj
    exact integrable_weighted_kernel _ _ _ _ (radius_pos (hs j hj) (hτ t ht)) (hfold t ht j hj)
  have hG : ∀ t ∈ T, ∀ j ∈ J, IntegrableOn
      (fun q => (2 * q * W t q) * shifted (τ t) (radius (s j) (τ t)) (f j) q)
      (Ioi 0) := by
    intro t ht j hj
    exact integrable_weighted_shifted _ _ _ _ (hfold t ht j hj)
  have hd : ∀ j ∈ J, ∀ᵐ q ∂(volume.restrict (Ioi (0 : ℝ))),
      ρ * (2 * q * f j q) + μ j * (s j ^ 2 * (2 * q * f j q) - 2 * q ^ 3 * f j q) ≤
        (2 * q * f j q) * V q +
          ∑ t ∈ T, (2 * q * f j q) * kernel (τ t) (W t) (radius (s j) (τ t)) q := by
    intro j hj
    filter_upwards [ae_restrict_mem measurableSet_Ioi] with q hq
    have hn : 0 ≤ 2 * q * f j q := mul_nonneg (mul_nonneg (by norm_num) hq.le) (hf0 j hj q hq)
    calc
      _ = (2 * q * f j q) * (ρ + μ j * (s j ^ 2 - q ^ 2)) := by ring
      _ ≤ (2 * q * f j q) *
          (V q + ∑ t ∈ T, kernel (τ t) (W t) (radius (s j) (τ t)) q) :=
        mul_le_mul_of_nonneg_left (hdual j hj q hq) hn
      _ = _ := by rw [mul_add, Finset.mul_sum]
  have hcV : ∀ᵐ q ∂(volume.restrict (Ioi (0 : ℝ))),
      (∑ j ∈ J, (2 * q * f j q) * V q) ≤ 2 * q * V q := by
    filter_upwards [ae_restrict_mem measurableSet_Ioi] with q hq
    calc
      _ = (2 * q * V q) * ∑ j ∈ J, f j q := by
        rw [Finset.mul_sum]
        apply Finset.sum_congr rfl
        intro j hj
        ring
      _ ≤ (2 * q * V q) * 1 := mul_le_mul_of_nonneg_left (hordinary q hq)
        (mul_nonneg (mul_nonneg (by norm_num) hq.le) (hV0 q hq))
      _ = _ := mul_one _
  have hcW : ∀ t ∈ T, ∀ᵐ q ∂(volume.restrict (Ioi (0 : ℝ))),
      (∑ j ∈ J, (2 * q * W t q) * shifted (τ t) (radius (s j) (τ t)) (f j) q) ≤
        2 * q * W t q := by
    intro t ht
    filter_upwards [ae_restrict_mem measurableSet_Ioi] with q hq
    rw [← Finset.mul_sum]
    simpa only [mul_one] using mul_le_mul_of_nonneg_left (hshift t ht q hq)
      (mul_nonneg (mul_nonneg (by norm_num) hq.le) (hW0 t ht q hq))
  have htransport : ∀ t ∈ T, ∀ j ∈ J,
      (∫ q in Ioi 0, (2 * q * f j q) * kernel (τ t) (W t) (radius (s j) (τ t)) q) =
        ∫ q in Ioi 0, (2 * q * W t q) * shifted (τ t) (radius (s j) (τ t)) (f j) q := by
    intro t ht j hj
    exact integral_weighted_kernel _ _ _ _ (radius_pos (hs j hj) (hτ t ht)) (hfold t ht j hj)
  have hh := finite_weighted_dual (ν := volume.restrict (Ioi (0 : ℝ))) J T
    (fun j q => 2 * q * f j q) (fun j q => 2 * q ^ 3 * f j q)
    V (fun q => 2 * q * V q)
    (fun t j q => kernel (τ t) (W t) (radius (s j) (τ t)) q)
    (fun t j q => shifted (τ t) (radius (s j) (τ t)) (f j) q)
    (fun t q => 2 * q * W t q) s μ ρ Q⁻¹
    hp he hV hW hpV hK hG hmass henergy hd hcV hcW htransport
  have hn : ρ * Q⁻¹ * (J.card : ℝ) = ρ * (J.card : ℝ) / Q := by ring
  rw [hn] at hh
  exact ⟨hh.1, by linarith [hh.2]⟩

/-- A positive ordinary slack makes the proved dual budget strict. The radial
theorem's second conclusion supplies `hbudget`; the actual Dirichlet proof
establishes `hslack` by continuity and failure of constant-function saturation. -/
theorem strict_bound_of_positive_slack {x c slack : ℝ}
    (hbudget : x + slack ≤ c) (hslack : 0 < slack) : x < c := by
  linarith

/-- Continuity at zero and failure of ordinary occupancy saturation imply a
strictly positive ordinary weighted gap. This proves the analytic strictness
mechanism; the assertion `F 0 < 1` is supplied by the actual Dirichlet
constant-function argument, which is outside this integral module. -/
theorem ordinary_gap_pos (V F : ℝ → ℝ) (hVc : Continuous V) (hFc : Continuous F)
    (hV0 : 0 < V 0) (hF0 : F 0 < 1)
    (hVn : ∀ q > 0, 0 ≤ V q) (hFcap : ∀ q > 0, F q ≤ 1)
    (hVint : IntegrableOn (fun q => 2 * q * V q) (Ioi 0))
    (hFint : IntegrableOn (fun q => 2 * q * V q * F q) (Ioi 0)) :
    0 < (∫ q in Ioi 0, 2 * q * V q) - ∫ q in Ioi 0, 2 * q * V q * F q := by
  let g : ℝ → ℝ := fun q => 2 * q * V q * (1 - F q)
  have hgc : Continuous g := by unfold g; fun_prop
  have hgi : IntegrableOn g (Ioi 0) := by
    apply (hVint.sub hFint).congr
    filter_upwards [] with q
    dsimp only [Pi.sub_apply, g]
    ring
  have hgn : 0 ≤ᵐ[volume.restrict (Ioi (0 : ℝ))] g := by
    filter_upwards [ae_restrict_mem measurableSet_Ioi] with q hq
    exact mul_nonneg (mul_nonneg (mul_nonneg (by norm_num) hq.le) (hVn q hq))
      (sub_nonneg.mpr (hFcap q hq))
  have hev : ∀ᶠ q in 𝓝 (0 : ℝ), 0 < V q ∧ F q < 1 :=
    (hVc.continuousAt.eventually (lt_mem_nhds hV0)).and
      (hFc.continuousAt.eventually (gt_mem_nhds hF0))
  obtain ⟨ε, hε, hb⟩ := Metric.mem_nhds_iff.mp hev
  have hhalf : 0 < ε / 2 := by linarith
  have hball : ε / 2 ∈ Metric.ball (0 : ℝ) ε := by
    rw [Metric.mem_ball, Real.dist_eq, sub_zero, abs_of_pos hhalf]
    linarith
  have hvals := hb hball
  have hgpos : 0 < g (ε / 2) :=
    mul_pos (mul_pos (mul_pos (by norm_num) hhalf) hvals.1) (sub_pos.mpr hvals.2)
  have hsupport : 0 < volume (Function.support g ∩ Ioi (0 : ℝ)) := by
    apply (hgc.isOpen_support.inter isOpen_Ioi).measure_pos volume
    exact ⟨ε / 2, ⟨ne_of_gt hgpos, hhalf⟩⟩
  have hpositive := (setIntegral_pos_iff_support_of_nonneg_ae hgn hgi).mpr hsupport
  have heq : (∫ q in Ioi 0, g q) =
      (∫ q in Ioi 0, 2 * q * V q) - ∫ q in Ioi 0, 2 * q * V q * F q := by
    rw [← integral_sub hVint hFint]
    apply setIntegral_congr_fun measurableSet_Ioi
    intro q hq
    dsimp only [g]
    ring
  rwa [heq] at hpositive

/-- The ordinary slack in the finite spectral theorem is strictly positive
under the stated zero-frequency condition. Finite-sum integration identifies
the slack with that in `ordinary_gap_pos`. -/
theorem finite_ordinary_gap_pos {ι : Type*} (J : Finset ι)
    (f : ι → ℝ → ℝ) (V : ℝ → ℝ)
    (hf : ∀ j ∈ J, Continuous (f j)) (hV : Continuous V)
    (hV0 : 0 < V 0) (hF0 : (∑ j ∈ J, f j 0) < 1)
    (hVn : ∀ q > 0, 0 ≤ V q) (hcap : ∀ q > 0, (∑ j ∈ J, f j q) ≤ 1)
    (hVint : IntegrableOn (fun q => 2 * q * V q) (Ioi 0))
    (hfint : ∀ j ∈ J, IntegrableOn (fun q => (2 * q * f j q) * V q) (Ioi 0)) :
    0 < (∫ q in Ioi 0, 2 * q * V q) -
      ∑ j ∈ J, ∫ q in Ioi 0, (2 * q * f j q) * V q := by
  have hsum : IntegrableOn (fun q => ∑ j ∈ J, (2 * q * f j q) * V q) (Ioi 0) :=
    integrable_finset_sum J hfint
  have hfun : (fun q => ∑ j ∈ J, (2 * q * f j q) * V q) =
      (fun q => 2 * q * V q * ∑ j ∈ J, f j q) := by
    funext q
    rw [Finset.mul_sum]
    apply Finset.sum_congr rfl
    intro j hj
    ring
  have hFint : IntegrableOn (fun q => 2 * q * V q * ∑ j ∈ J, f j q) (Ioi 0) := by
    rwa [hfun] at hsum
  have hcont : Continuous (fun q => ∑ j ∈ J, f j q) := continuous_finset_sum J hf
  have hp := ordinary_gap_pos V (fun q => ∑ j ∈ J, f j q) hV hcont hV0 hF0
    hVn hcap hVint hFint
  rw [← hfun, integral_finset_sum J hfint] at hp
  exact hp

end Polya.MultishiftDual
