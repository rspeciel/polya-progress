import Polya.CrossingDensity
import Mathlib.MeasureTheory.Integral.Bochner.Basic
import Mathlib.MeasureTheory.Function.L2Space
import Mathlib.Analysis.SpecialFunctions.Sqrt
import Mathlib.Analysis.Distribution.SchwartzSpace.Fourier

/-!
# Averaged variation over an arbitrary measure space

These are actual Bochner-integral theorems. The spectral index set is finite;
the sample space and its measure are arbitrary. Integrability of the positive
Rayleigh part is proved before integral monotonicity is used. Coordinate frame
bounds are explicit inputs, while the integrated AVP is a conclusion.

The last section applies mathlib's proved Schwartz Plancherel theorem to an
explicit Fourier integral. It does not establish heat-kernel bounds, a Dirichlet
spectral expansion, or the full planar Pólya conjecture.
-/

namespace Polya.IntegratedAVP

noncomputable section

open scoped BigOperators ENNReal
open MeasureTheory Filter

variable {α ι V : Type*} [MeasurableSpace α] {μ : Measure α}

/-- Integrability of the finite spectral Rayleigh function follows from the
integrability of its coordinate masses, with arbitrary signed spectral values. -/
theorem integrable_rayleigh (s : Finset ι) (eigenvalue : ι → ℝ) (f : ι → α → ℝ)
    (hf : ∀ i ∈ s, Integrable (f i) μ) :
    Integrable (fun x => ∑ i ∈ s, eigenvalue i * f i x) μ := by
  exact integrable_finset_sum s fun i hi => (hf i hi).const_mul (eigenvalue i)

theorem integrable_positive_rayleigh (s : Finset ι) (eigenvalue : ι → ℝ)
    (f : ι → α → ℝ) (hf : ∀ i ∈ s, Integrable (f i) μ) :
    Integrable (fun x => max (∑ i ∈ s, eigenvalue i * f i x) 0) μ :=
  (integrable_rayleigh s eigenvalue f hf).pos_part

/-- The positive Rayleigh integral is bounded by the positive spectral masses.
Nonnegativity is needed only almost everywhere, separately for each coordinate. -/
theorem integral_positive_rayleigh_le (s : Finset ι) (eigenvalue : ι → ℝ)
    (f : ι → α → ℝ) (hf : ∀ i ∈ s, Integrable (f i) μ)
    (hnonneg : ∀ i ∈ s, ∀ᵐ x ∂μ, 0 ≤ f i x) :
    (∫ x, max (∑ i ∈ s, eigenvalue i * f i x) 0 ∂μ) ≤
      ∑ i ∈ s, max (eigenvalue i) 0 * ∫ x, f i x ∂μ := by
  have hmajorant := integrable_rayleigh s (fun i => max (eigenvalue i) 0) f hf
  calc
    _ ≤ ∫ x, ∑ i ∈ s, max (eigenvalue i) 0 * f i x ∂μ := by
      apply integral_mono_ae (integrable_positive_rayleigh s eigenvalue f hf) hmajorant
      filter_upwards [(Filter.eventually_all_finset s).mpr hnonneg] with x hx
      exact Polya.Elimination.positivePart_rayleigh_le s eigenvalue (fun i => f i x) hx
    _ = _ := by
      rw [integral_finset_sum s (fun i hi => (hf i hi).const_mul (max (eigenvalue i) 0))]
      simp only [integral_const_mul]

/-- Arbitrary-measure AVP with a uniform coordinate frame bound `L`. -/
theorem integral_frame_avp (s : Finset ι) (eigenvalue : ι → ℝ)
    (f : ι → α → ℝ) (L : ℝ) (hf : ∀ i ∈ s, Integrable (f i) μ)
    (hnonneg : ∀ i ∈ s, ∀ᵐ x ∂μ, 0 ≤ f i x)
    (hframe : ∀ i ∈ s, (∫ x, f i x ∂μ) ≤ L) :
    (∫ x, max (∑ i ∈ s, eigenvalue i * f i x) 0 ∂μ) ≤
      L * ∑ i ∈ s, max (eigenvalue i) 0 := by
  calc
    _ ≤ ∑ i ∈ s, max (eigenvalue i) 0 * ∫ x, f i x ∂μ :=
      integral_positive_rayleigh_le s eigenvalue f hf hnonneg
    _ ≤ ∑ i ∈ s, max (eigenvalue i) 0 * L := by
      exact Finset.sum_le_sum fun i hi =>
        mul_le_mul_of_nonneg_left (hframe i hi) (le_max_right (eigenvalue i) 0)
    _ = _ := by rw [← Finset.sum_mul]; ring

/-- The `L²` norm-square identity for arbitrary normed-group-valued functions.
This identifies the concrete Bochner integral with the quotient-space norm. -/
theorem norm_toLp_two_sq [NormedAddCommGroup V] (f : α → V) (hf : MemLp f 2 μ) :
    ‖hf.toLp f‖ ^ 2 = ∫ x, ‖f x‖ ^ 2 ∂μ := by
  have he : eLpNorm f 2 μ = ENNReal.ofReal (Real.sqrt (∫ x, ‖f x‖ ^ 2 ∂μ)) := by
    rw [hf.eLpNorm_eq_integral_rpow_norm (by norm_num) (by norm_num)]
    congr 1
    norm_num [Real.sqrt_eq_rpow]
  rw [Lp.norm_toLp, he, ENNReal.toReal_ofReal (Real.sqrt_nonneg _)]
  exact Real.sq_sqrt (integral_nonneg fun x => sq_nonneg ‖f x‖)

/-- The actual integral AVP for square-integrable coefficient functions.
The coefficient space may be real, complex, or any normed additive group. -/
theorem integral_L2_frame_avp [NormedAddCommGroup V] (s : Finset ι)
    (eigenvalue : ι → ℝ) (U : ι → α → V) (L : ℝ)
    (hU : ∀ i ∈ s, MemLp (U i) 2 μ)
    (hframe : ∀ i ∈ s, (∫ x, ‖U i x‖ ^ 2 ∂μ) ≤ L) :
    Integrable (fun x => max (∑ i ∈ s, eigenvalue i * ‖U i x‖ ^ 2) 0) μ ∧
      (∫ x, max (∑ i ∈ s, eigenvalue i * ‖U i x‖ ^ 2) 0 ∂μ) ≤
        L * ∑ i ∈ s, max (eigenvalue i) 0 := by
  have hmass : ∀ i ∈ s, Integrable (fun x => ‖U i x‖ ^ 2) μ := by
    intro i hi
    exact (memLp_two_iff_integrable_sq_norm (hU i hi).aestronglyMeasurable).mp (hU i hi)
  exact ⟨integrable_positive_rayleigh s eigenvalue _ hmass,
    integral_frame_avp s eigenvalue _ L hmass (fun i _ => ae_of_all _ fun x => sq_nonneg _) hframe⟩

/-- A frame bound stated in the actual `L²` quotient-space norm implies the
integral AVP; the integral norm identification is proved in this module. -/
theorem integral_L2_norm_frame_avp [NormedAddCommGroup V] (s : Finset ι)
    (eigenvalue : ι → ℝ) (U : ι → α → V) (L : ℝ)
    (hU : ∀ i ∈ s, MemLp (U i) 2 μ)
    (hframe : ∀ i (hi : i ∈ s), ‖(hU i hi).toLp (U i)‖ ^ 2 ≤ L) :
    (∫ x, max (∑ i ∈ s, eigenvalue i * ‖U i x‖ ^ 2) 0 ∂μ) ≤
      L * ∑ i ∈ s, max (eigenvalue i) 0 := by
  apply (integral_L2_frame_avp s eigenvalue U L hU ?_).2
  intro i hi
  rw [← norm_toLp_two_sq (U i) (hU i hi)]
  exact hframe i hi

/-- A measurable response need not itself be integrable. A finite nonnegative
spectral majorant proves integrability of its positive part and bounds its
actual integral. This accommodates responses negative away from a frequency ball. -/
theorem integral_spectral_majorant (s : Finset ι) (eigenvalue : ι → ℝ)
    (f : ι → α → ℝ) (response : α → ℝ) (L : ℝ)
    (hf : ∀ i ∈ s, Integrable (f i) μ)
    (hnonneg : ∀ i ∈ s, ∀ᵐ x ∂μ, 0 ≤ f i x)
    (hframe : ∀ i ∈ s, (∫ x, f i x ∂μ) ≤ L)
    (hresponse : AEStronglyMeasurable response μ)
    (hbound : ∀ᵐ x ∂μ, response x ≤ ∑ i ∈ s, max (eigenvalue i) 0 * f i x) :
    Integrable (fun x => max (response x) 0) μ ∧
      (∫ x, max (response x) 0 ∂μ) ≤ L * ∑ i ∈ s, max (eigenvalue i) 0 := by
  have hmajorant := integrable_rayleigh s (fun i => max (eigenvalue i) 0) f hf
  have hle : ∀ᵐ x ∂μ, max (response x) 0 ≤ ∑ i ∈ s, max (eigenvalue i) 0 * f i x := by
    filter_upwards [hbound, (Filter.eventually_all_finset s).mpr hnonneg] with x hx hf0
    apply max_le hx
    exact Finset.sum_nonneg fun i hi => mul_nonneg (le_max_right _ _) (hf0 i hi)
  have hpos : Integrable (fun x => max (response x) 0) μ := by
    apply hmajorant.mono_nonneg (by fun_prop) (ae_of_all _ fun x => le_max_right _ _) hle
  refine ⟨hpos, ?_⟩
  calc
    _ ≤ ∫ x, ∑ i ∈ s, max (eigenvalue i) 0 * f i x ∂μ := integral_mono_ae hpos hmajorant hle
    _ = ∑ i ∈ s, max (eigenvalue i) 0 * ∫ x, f i x ∂μ := by
      rw [integral_finset_sum s (fun i hi => (hf i hi).const_mul (max (eigenvalue i) 0))]
      simp only [integral_const_mul]
    _ ≤ L * ∑ i ∈ s, max (eigenvalue i) 0 := by
      rw [Finset.mul_sum]
      apply Finset.sum_le_sum
      intro i hi
      nlinarith [hframe i hi, le_max_right (eigenvalue i) 0]

/-- The actual smooth regularization of the norm of a finite real family. -/
def regularizedDensity {E : Type*} (s : Finset ι) (U : ι → E → ℝ) (ε : ℝ) : E → ℝ :=
  fun x => Real.sqrt ((∑ i ∈ s, U i x ^ 2) + ε ^ 2) - ε

section DifferentiableDensity

variable {E : Type*} [NormedAddCommGroup E] [NormedSpace ℝ E]

/-- The directional value of the actual Fréchet derivative of the regularized
density. Differentiability is assumed only at the point under consideration. -/
theorem regularizedDensity_fderiv_apply (s : Finset ι) (U : ι → E → ℝ)
    (ε : ℝ) (hε : 0 < ε) (x v : E)
    (hU : ∀ i ∈ s, DifferentiableAt ℝ (U i) x) :
    (fderiv ℝ (regularizedDensity s U ε) x) v =
      (∑ i ∈ s, U i x * (fderiv ℝ (U i) x) v) /
        Real.sqrt ((∑ i ∈ s, U i x ^ 2) + ε ^ 2) := by
  have hden : 0 < (∑ i ∈ s, U i x ^ 2) + ε ^ 2 :=
    add_pos_of_nonneg_of_pos (Finset.sum_nonneg fun i _ => sq_nonneg _) (sq_pos_of_pos hε)
  have hsum := (HasFDerivAt.fun_sum (fun i hi => (hU i hi).hasFDerivAt.pow 2)).add_const (ε ^ 2)
  have hphi := (hsum.sqrt (ne_of_gt hden)).sub_const ε
  change (fderiv ℝ (fun y => Real.sqrt ((∑ i ∈ s, U i y ^ 2) + ε ^ 2) - ε) x) v = _
  rw [hphi.fderiv]
  simp only [ContinuousLinearMap.smul_apply, ContinuousLinearMap.sum_apply,
    Nat.reduceSub, pow_one, smul_eq_mul, nsmul_eq_mul, Nat.cast_ofNat]
  have hsum' : (∑ i ∈ s, 2 * U i x * (fderiv ℝ (U i) x) v) =
      2 * ∑ i ∈ s, U i x * (fderiv ℝ (U i) x) v := by
    rw [Finset.mul_sum]
    apply Finset.sum_congr rfl
    intro i hi
    ring
  rw [hsum']
  have hsqrt : Real.sqrt ((∑ i ∈ s, U i x ^ 2) + ε ^ 2) ≠ 0 :=
    ne_of_gt (Real.sqrt_pos.mpr hden)
  field_simp

/-- Actual differentiable-family radial energy is bounded by the skew-subtracted
directional derivative energy, including points where every family value vanishes. -/
theorem regularizedDensity_directional_bound (s : Finset ι) (U : ι → E → ℝ)
    (A : ι → ι → ℝ) (hA : ∀ i ∈ s, ∀ j ∈ s, A i j = -A j i)
    (ε : ℝ) (hε : 0 < ε) (x v : E)
    (hU : ∀ i ∈ s, DifferentiableAt ℝ (U i) x) :
    ((fderiv ℝ (regularizedDensity s U ε) x) v) ^ 2 ≤
      ∑ i ∈ s, ((fderiv ℝ (U i) x) v - ∑ j ∈ s, A i j * U j x) ^ 2 := by
  rw [regularizedDensity_fderiv_apply s U ε hε x v hU, div_pow,
    Real.sq_sqrt (add_nonneg (Finset.sum_nonneg fun i _ => sq_nonneg _) (sq_nonneg ε))]
  exact Polya.CrossingDensity.regularized_radial_residual_bound s A hA (fun i => U i x)
    (fun i => (fderiv ℝ (U i) x) v) ((∑ i ∈ s, U i x ^ 2) + ε ^ 2)
    (add_pos_of_nonneg_of_pos (Finset.sum_nonneg fun i _ => sq_nonneg _) (sq_pos_of_pos hε))
    (le_add_of_nonneg_right (sq_nonneg ε))

/-- Measurability of the actual density derivative follows from measurable family
values and directional derivatives; no Borel assumption on the domain is needed. -/
theorem aestronglyMeasurable_regularizedDensity_directional [MeasurableSpace E]
    (ν : Measure E) (s : Finset ι) (U : ι → E → ℝ) (ε : ℝ) (hε : 0 < ε) (v : E)
    (hdiff : ∀ i ∈ s, Differentiable ℝ (U i))
    (hU : ∀ i ∈ s, AEStronglyMeasurable (U i) ν)
    (hD : ∀ i ∈ s, AEStronglyMeasurable (fun x => (fderiv ℝ (U i) x) v) ν) :
    AEStronglyMeasurable (fun x => (fderiv ℝ (regularizedDensity s U ε) x) v) ν := by
  have hnum : AEStronglyMeasurable
      (fun x => ∑ i ∈ s, U i x * (fderiv ℝ (U i) x) v) ν :=
    s.aestronglyMeasurable_fun_sum fun i hi => (hU i hi).mul (hD i hi)
  have hsum : AEStronglyMeasurable (fun x => ∑ i ∈ s, U i x ^ 2) ν :=
    s.aestronglyMeasurable_fun_sum fun i hi => (hU i hi).pow 2
  have hden := Real.continuous_sqrt.comp_aestronglyMeasurable (hsum.add_const (ε ^ 2))
  have heq : (fun x => (fderiv ℝ (regularizedDensity s U ε) x) v) =
      (fun x => (∑ i ∈ s, U i x * (fderiv ℝ (U i) x) v) /
        Real.sqrt ((∑ i ∈ s, U i x ^ 2) + ε ^ 2)) := by
    funext x
    exact regularizedDensity_fderiv_apply s U ε hε x v (fun i hi => hdiff i hi x)
  rw [heq]
  exact hnum.div₀ hden

/-- An actual integral energy inequality for differentiable families. Its left
side is proved integrable from `L²` data and skew cancellation, before integrating
the directional estimate. This includes the regularization at common zeros. -/
theorem integral_regularizedDensity_directional_bound [MeasurableSpace E]
    (ν : Measure E) (s : Finset ι) (U : ι → E → ℝ)
    (A : ι → ι → ℝ) (hA : ∀ i ∈ s, ∀ j ∈ s, A i j = -A j i)
    (ε : ℝ) (hε : 0 < ε) (v : E)
    (hdiff : ∀ i ∈ s, Differentiable ℝ (U i))
    (hU : ∀ i ∈ s, MemLp (U i) 2 ν)
    (hD : ∀ i ∈ s, MemLp (fun x => (fderiv ℝ (U i) x) v) 2 ν) :
    Integrable (fun x => ((fderiv ℝ (regularizedDensity s U ε) x) v) ^ 2) ν ∧
      (∫ x, ((fderiv ℝ (regularizedDensity s U ε) x) v) ^ 2 ∂ν) ≤
        ∑ i ∈ s, ∫ x, ((fderiv ℝ (U i) x) v - ∑ j ∈ s, A i j * U j x) ^ 2 ∂ν := by
  have hR : ∀ i ∈ s, MemLp
      (fun x => (fderiv ℝ (U i) x) v - ∑ j ∈ s, A i j * U j x) 2 ν := by
    intro i hi
    exact (hD i hi).sub (memLp_finset_sum s (fun j hj => (hU j hj).const_mul (A i j)))
  have hint : ∀ i ∈ s, Integrable
      (fun x => ((fderiv ℝ (U i) x) v - ∑ j ∈ s, A i j * U j x) ^ 2) ν :=
    fun i hi => (hR i hi).integrable_sq
  have hmajorant := integrable_finset_sum s hint
  have hmeas := aestronglyMeasurable_regularizedDensity_directional ν s U ε hε v hdiff
    (fun i hi => (hU i hi).aestronglyMeasurable) (fun i hi => (hD i hi).aestronglyMeasurable)
  have hle := fun x => regularizedDensity_directional_bound s U A hA ε hε x v
    (fun i hi => hdiff i hi x)
  have henergy : Integrable (fun x => ((fderiv ℝ (regularizedDensity s U ε) x) v) ^ 2) ν :=
    hmajorant.mono_nonneg (hmeas.pow 2) (ae_of_all ν fun x => sq_nonneg _)
      (ae_of_all ν hle)
  refine ⟨henergy, ?_⟩
  calc
    _ ≤ ∫ x, ∑ i ∈ s, ((fderiv ℝ (U i) x) v - ∑ j ∈ s, A i j * U j x) ^ 2 ∂ν :=
      integral_mono henergy hmajorant hle
    _ = _ := integral_finset_sum s hint

end DifferentiableDensity

section SchwartzModulation

variable {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E]
  [FiniteDimensional ℝ E] [MeasurableSpace E] [BorelSpace E]

open scoped FourierTransform RealInnerProductSpace

/-- A concrete Fourier coefficient, with mathlib's phase `exp(-2π i ⟪x,ξ⟫)`.
The frequency measure is ordinary Lebesgue measure, with no extra prefactor. -/
def modulationCoefficient (φ u : E → ℂ) (ξ : E) : ℂ :=
  ∫ x, Complex.exp ((↑(-2 * Real.pi * ⟪x, ξ⟫) * Complex.I)) * (φ x * u x)

/-- The displayed coefficient is the actual Fourier integral of the Schwartz
product, not an abstractly selected isometry of `L²`. -/
theorem modulationCoefficient_eq_schwartz_fourier (φ : E → ℂ)
    (hφ : φ.HasTemperateGrowth) (u : SchwartzMap E ℂ) (ξ : E) :
    modulationCoefficient φ u ξ =
      𝓕 (SchwartzMap.smulLeftCLM ℂ φ u) ξ := by
  rw [SchwartzMap.fourier_coe, Real.fourier_eq']
  simp only [modulationCoefficient, SchwartzMap.smulLeftCLM_apply_apply hφ, smul_eq_mul]

/-- Exact Plancherel identity and integrability for the concrete Fourier
coefficient of a Schwartz function times a smooth temperate multiplier. -/
theorem integral_modulationCoefficient_norm_sq (φ : E → ℂ)
    (hφ : φ.HasTemperateGrowth) (u : SchwartzMap E ℂ) :
    Integrable (fun ξ => ‖modulationCoefficient φ u ξ‖ ^ 2) ∧
      (∫ ξ, ‖modulationCoefficient φ u ξ‖ ^ 2) = ∫ x, ‖φ x * u x‖ ^ 2 := by
  let g := SchwartzMap.smulLeftCLM ℂ φ u
  simp_rw [modulationCoefficient_eq_schwartz_fourier φ hφ u]
  refine ⟨?_, ?_⟩
  · exact (memLp_two_iff_integrable_sq_norm (𝓕 g).continuous.aestronglyMeasurable).mp
      ((𝓕 g).memLp 2)
  · rw [SchwartzMap.integral_norm_sq_fourier]
    simp only [SchwartzMap.smulLeftCLM_apply_apply hφ, smul_eq_mul]

/-- A bounded smooth temperate multiplier gives the concrete continuum frame
bound. The mass bound on `φ` is used pointwise, and Plancherel is already proved. -/
theorem schwartz_modulation_frame_bound (φ : E → ℂ)
    (hφ : φ.HasTemperateGrowth) (u : SchwartzMap E ℂ) (M : ℝ)
    (hM : 0 ≤ M) (hbound : ∀ x, ‖φ x‖ ≤ M) :
    (∫ ξ, ‖modulationCoefficient φ u ξ‖ ^ 2) ≤ M ^ 2 * ∫ x, ‖u x‖ ^ 2 := by
  rw [(integral_modulationCoefficient_norm_sq φ hφ u).2, ← integral_const_mul]
  have hu : Integrable (fun x => ‖u x‖ ^ 2) :=
    (memLp_two_iff_integrable_sq_norm u.continuous.aestronglyMeasurable).mp (u.memLp 2)
  have hg : Integrable (fun x => ‖φ x * u x‖ ^ 2) := by
    have h := (SchwartzMap.smulLeftCLM ℂ φ u).memLp 2
    have hi := (memLp_two_iff_integrable_sq_norm h.aestronglyMeasurable).mp h
    simpa only [SchwartzMap.smulLeftCLM_apply_apply hφ, smul_eq_mul] using hi
  apply integral_mono hg (hu.const_mul (M ^ 2))
  intro x
  dsimp only
  rw [norm_mul, mul_pow]
  exact mul_le_mul_of_nonneg_right (sq_le_sq₀ (norm_nonneg _) hM |>.mpr (hbound x))
    (sq_nonneg ‖u x‖)

/-- Continuum AVP for explicit Fourier coefficients of a finite Schwartz family.
The coordinate frame bound is derived from the multiplier bound and Plancherel. -/
theorem integral_schwartz_modulation_avp (s : Finset ι) (eigenvalue : ι → ℝ)
    (φ : E → ℂ) (hφ : φ.HasTemperateGrowth) (U : ι → SchwartzMap E ℂ)
    (M : ℝ) (hM : 0 ≤ M) (hbound : ∀ x, ‖φ x‖ ≤ M)
    (hnorm : ∀ i ∈ s, (∫ x, ‖U i x‖ ^ 2) ≤ 1) :
    (∫ ξ, max (∑ i ∈ s, eigenvalue i * ‖modulationCoefficient φ (U i) ξ‖ ^ 2) 0) ≤
      M ^ 2 * ∑ i ∈ s, max (eigenvalue i) 0 := by
  apply integral_frame_avp s eigenvalue (fun i ξ => ‖modulationCoefficient φ (U i) ξ‖ ^ 2)
    (M ^ 2)
    (fun i _ => (integral_modulationCoefficient_norm_sq φ hφ (U i)).1)
    (fun i _ => ae_of_all _ fun ξ => sq_nonneg _) ?_
  intro i hi
  calc
    _ ≤ M ^ 2 * ∫ x, ‖U i x‖ ^ 2 := schwartz_modulation_frame_bound φ hφ (U i) M hM hbound
    _ ≤ M ^ 2 * 1 := mul_le_mul_of_nonneg_left (hnorm i hi) (sq_nonneg M)
    _ = M ^ 2 := mul_one _

end SchwartzModulation

end

end Polya.IntegratedAVP
