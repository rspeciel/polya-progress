import Mathlib.MeasureTheory.Function.L2Space
import Mathlib.Analysis.InnerProductSpace.Orthonormal
import Mathlib.Analysis.InnerProductSpace.PiL2
import Mathlib.Analysis.Complex.Trigonometric
import Mathlib.MeasureTheory.Measure.Lebesgue.Basic
import Mathlib.Tactic

/-!
# The actual finite-measure Fourier Bessel budget

The test function is a concrete vector-valued unit phase times one unit
direction. Its L² norm is computed from the measure, and the resulting
integral Bessel inequality has no assumed norm or area budget.

Mathlib inner products are conjugate-linear in their first variable.
-/

noncomputable section

open MeasureTheory Set
open scoped BigOperators ENNReal ComplexConjugate

namespace Polya.MultishiftFourierBessel

variable {α E ι : Type*} [MeasurableSpace α] {μ : Measure α}
variable [NormedAddCommGroup E] [InnerProductSpace ℂ E]

local notation "⟪" x ", " y "⟫" => inner ℂ x y

def phaseTest (c : ℝ) (phase : α → ℂ) (d : E) (x : α) : E :=
  ((c : ℂ) * phase x) • d

omit [MeasurableSpace α] in
theorem norm_phaseTest (c : ℝ) (phase : α → ℂ) (d : E)
    (hphase : ∀ x, ‖phase x‖ = 1) (hd : ‖d‖ = 1) (x : α) :
    ‖phaseTest c phase d x‖ = |c| := by
  simp [phaseTest, norm_smul, hphase x, hd]

theorem memLp_phaseTest [IsFiniteMeasure μ] (c : ℝ) (phase : α → ℂ) (d : E)
    (hmeas : AEStronglyMeasurable phase μ) (hphase : ∀ x, ‖phase x‖ = 1)
    (hd : ‖d‖ = 1) : MemLp (phaseTest c phase d) 2 μ := by
  apply MemLp.of_bound (by unfold phaseTest; fun_prop) |c|
  filter_upwards [] with x
  exact (norm_phaseTest c phase d hphase hd x).le

omit [InnerProductSpace ℂ E] in
/-- The quotient-space norm is the actual integral of the squared pointwise norm. -/
theorem norm_toLp_sq (f : α → E) (hf : MemLp f 2 μ) :
    ‖hf.toLp f‖ ^ 2 = ∫ x, ‖f x‖ ^ 2 ∂μ := by
  have he : eLpNorm f 2 μ = ENNReal.ofReal (Real.sqrt (∫ x, ‖f x‖ ^ 2 ∂μ)) := by
    rw [hf.eLpNorm_eq_integral_rpow_norm (by norm_num) (by norm_num)]
    congr 1
    norm_num [Real.sqrt_eq_rpow]
  rw [Lp.norm_toLp, he, ENNReal.toReal_ofReal (Real.sqrt_nonneg _)]
  exact Real.sq_sqrt (integral_nonneg fun x => sq_nonneg ‖f x‖)

/-- The exact single-direction norm budget, independent of the dimension of E. -/
theorem norm_phaseTest_toLp_sq [IsFiniteMeasure μ] (c : ℝ) (phase : α → ℂ) (d : E)
    (hmeas : AEStronglyMeasurable phase μ) (hphase : ∀ x, ‖phase x‖ = 1)
    (hd : ‖d‖ = 1) :
    ‖(memLp_phaseTest c phase d hmeas hphase hd).toLp (phaseTest c phase d)‖ ^ 2 =
      c ^ 2 * μ.real univ := by
  rw [norm_toLp_sq]
  simp only [norm_phaseTest c phase d hphase hd, sq_abs, integral_const,
    smul_eq_mul]
  ring

def coefficient (c : ℝ) (phase : α → ℂ) (d : E) (w : α →₂[μ] E) : ℂ :=
  ∫ x, (c : ℂ) * conj (phase x) * ⟪d, w x⟫ ∂μ

/-- The integral coefficient is the inner product with the concrete L² test. -/
theorem inner_phaseTest [IsFiniteMeasure μ] (c : ℝ) (phase : α → ℂ) (d : E)
    (hmeas : AEStronglyMeasurable phase μ) (hphase : ∀ x, ‖phase x‖ = 1)
    (hd : ‖d‖ = 1) (w : α →₂[μ] E) :
    ⟪(memLp_phaseTest c phase d hmeas hphase hd).toLp (phaseTest c phase d), w⟫ =
      coefficient c phase d w := by
  rw [L2.inner_def]
  unfold coefficient
  apply integral_congr_ae
  filter_upwards [MemLp.coeFn_toLp (memLp_phaseTest c phase d hmeas hphase hd)] with x hx
  rw [hx]
  simp [phaseTest, inner_smul_left, map_mul, mul_assoc]

/-- Bessel for explicit integral coefficients. The measure budget is derived
from the test norm, rather than an input hypothesis. -/
theorem integral_coefficient_bessel [IsFiniteMeasure μ]
    (w : ι → α →₂[μ] E) (hw : Orthonormal ℂ w)
    (c : ℝ) (phase : α → ℂ) (d : E)
    (hmeas : AEStronglyMeasurable phase μ) (hphase : ∀ x, ‖phase x‖ = 1)
    (hd : ‖d‖ = 1) (J : Finset ι) :
    ∑ j ∈ J, ‖coefficient c phase d (w j)‖ ^ 2 ≤ c ^ 2 * μ.real univ := by
  let ψ := (memLp_phaseTest c phase d hmeas hphase hd).toLp (phaseTest c phase d)
  have hb := hw.sum_inner_products_le ψ (s := J)
  calc
    _ = ∑ j ∈ J, ‖⟪w j, ψ⟫‖ ^ 2 := by
      apply Finset.sum_congr rfl
      intro j hj
      rw [← inner_phaseTest c phase d hmeas hphase hd (w j)]
      dsimp only [ψ]
      rw [norm_inner_symm]
    _ ≤ ‖ψ‖ ^ 2 := hb
    _ = _ := norm_phaseTest_toLp_sq c phase d hmeas hphase hd

section VectorIntegral

variable [CompleteSpace E]

/-- Actual vector-valued Fourier-type integral on the finite measure space. -/
def evaluation (c : ℝ) (phase : α → ℂ) (w : α →₂[μ] E) : E :=
  ∫ x, ((c : ℂ) * conj (phase x)) • w x ∂μ

omit [CompleteSpace E] in
theorem integrable_evaluation_integrand [IsFiniteMeasure μ]
    (c : ℝ) (phase : α → ℂ) (hmeas : AEStronglyMeasurable phase μ)
    (hphase : ∀ x, ‖phase x‖ = 1) (w : α →₂[μ] E) :
    Integrable (fun x => ((c : ℂ) * conj (phase x)) • w x) μ := by
  have hw : Integrable w μ := MemLp.integrable (by norm_num) (Lp.memLp w)
  exact hw.bdd_smul |c| (by fun_prop) (by
    filter_upwards [] with x
    simp [hphase x])

theorem inner_evaluation [IsFiniteMeasure μ] (c : ℝ) (phase : α → ℂ) (d : E)
    (hmeas : AEStronglyMeasurable phase μ) (hphase : ∀ x, ‖phase x‖ = 1)
    (w : α →₂[μ] E) :
    ⟪d, evaluation c phase w⟫ = coefficient c phase d w := by
  unfold evaluation coefficient
  rw [← integral_inner (integrable_evaluation_integrand c phase hmeas hphase w) d]
  simp only [inner_smul_right]
  rfl

/-- Rank-one vector evaluation consumes one area budget. Collinearity and
orthonormality are the structural inputs; the measure factor is a conclusion. -/
theorem rank_one_integral_bessel [IsFiniteMeasure μ]
    (w : ι → α →₂[μ] E) (hw : Orthonormal ℂ w)
    (c : ℝ) (phase : α → ℂ) (d : E)
    (hmeas : AEStronglyMeasurable phase μ) (hphase : ∀ x, ‖phase x‖ = 1)
    (hd : ‖d‖ = 1) (z : ι → ℂ)
    (hz : ∀ j, evaluation c phase (w j) = z j • d) (J : Finset ι) :
    ∑ j ∈ J, ‖z j‖ ^ 2 ≤ c ^ 2 * μ.real univ := by
  have hcoef : ∀ j, coefficient c phase d (w j) = z j := by
    intro j
    rw [← inner_evaluation c phase d hmeas hphase (w j), hz j,
      inner_smul_right, inner_self_eq_norm_sq_to_K, hd]
    simp
  simpa only [hcoef] using integral_coefficient_bessel w hw c phase d hmeas hphase hd J

end VectorIntegral

section Plane

abbrev Plane := ℝ × ℝ

/-- The positive plane-wave phase; its conjugate is the Fourier phase. -/
def planePhase (ξ x : Plane) : ℂ :=
  Complex.exp (((x.1 * ξ.1 + x.2 * ξ.2 : ℝ) : ℂ) * Complex.I)

theorem continuous_planePhase (ξ : Plane) : Continuous (planePhase ξ) := by
  unfold planePhase
  fun_prop

theorem norm_planePhase (ξ x : Plane) : ‖planePhase ξ x‖ = 1 :=
  Complex.norm_exp_ofReal_mul_I _

theorem conj_planePhase (ξ x : Plane) : conj (planePhase ξ x) =
    Complex.exp (-(((x.1 * ξ.1 + x.2 * ξ.2 : ℝ) : ℂ) * Complex.I)) := by
  unfold planePhase
  rw [← Complex.exp_conj]
  simp [map_mul]

/-- The concrete evaluation uses the negative Fourier sign. -/
theorem evaluation_planePhase [CompleteSpace E] (Ω : Set Plane) (ξ : Plane)
    (c : ℝ) (w : Plane →₂[volume.restrict Ω] E) :
    evaluation c (planePhase ξ) w =
      ∫ x in Ω, ((c : ℂ) *
        Complex.exp (-(((x.1 * ξ.1 + x.2 * ξ.2 : ℝ) : ℂ) * Complex.I))) • w x := by
  simp only [evaluation, conj_planePhase]

/-- The planar area coefficient for the unitary two-dimensional Fourier
normalization, proved from the concrete test function. Boundedness supplies
finite measure; no boundary regularity or connectedness is used. -/
theorem planar_rank_one_bessel [CompleteSpace E]
    (Ω : Set Plane) (hΩ : Bornology.IsBounded Ω)
    (w : ι → Plane →₂[volume.restrict Ω] E) (hw : Orthonormal ℂ w)
    (ξ : Plane) (d : E) (hd : ‖d‖ = 1) (z : ι → ℂ)
    (hz : ∀ j, evaluation ((2 * Real.pi)⁻¹) (planePhase ξ) (w j) = z j • d)
    (J : Finset ι) :
    ∑ j ∈ J, ‖z j‖ ^ 2 ≤ volume.real Ω / (4 * Real.pi ^ 2) := by
  letI : IsFiniteMeasure (volume.restrict Ω) :=
    isFiniteMeasure_restrict.mpr (hΩ.measure_lt_top (μ := volume)).ne
  have hmeas : AEStronglyMeasurable (planePhase ξ) (volume.restrict Ω) :=
    (continuous_planePhase ξ).aestronglyMeasurable
  have hb := rank_one_integral_bessel w hw ((2 * Real.pi)⁻¹) (planePhase ξ) d
    hmeas (norm_planePhase ξ) hd z hz J
  have hc : ((2 * Real.pi)⁻¹) ^ 2 * (volume.restrict Ω).real univ =
      volume.real Ω / (4 * Real.pi ^ 2) := by
    simp only [Measure.real, Measure.restrict_apply_univ]
    field_simp
    ring
  rwa [hc] at hb

/-- Ordinary scalar Fourier occupancy is a direct special case, with no
collinearity assumption to verify. -/
theorem planar_scalar_bessel (Ω : Set Plane) (hΩ : Bornology.IsBounded Ω)
    (u : ι → Plane →₂[volume.restrict Ω] ℂ) (hu : Orthonormal ℂ u)
    (ξ : Plane) (J : Finset ι) :
    ∑ j ∈ J, ‖evaluation ((2 * Real.pi)⁻¹) (planePhase ξ) (u j)‖ ^ 2 ≤
      volume.real Ω / (4 * Real.pi ^ 2) := by
  apply planar_rank_one_bessel Ω hΩ u hu ξ (1 : ℂ) (by simp)
    (fun j => evaluation ((2 * Real.pi)⁻¹) (planePhase ξ) (u j))
    (fun j => by simp)

/-- The common Fourier factor and energy normalization retain exactly the
factor one half in the shifted cap. -/
theorem normalized_coefficient_sq (a b : ℝ) (hb : 0 ≤ b) (z : ℂ) :
    ‖((Real.sqrt b : ℂ) * z) / (Real.sqrt (2 * a ^ 2) : ℂ)‖ ^ 2 =
      b / 2 * (‖z‖ ^ 2 / a ^ 2) := by
  rw [norm_div, norm_mul, div_pow, mul_pow, Complex.norm_real,
    Complex.norm_real, Real.norm_eq_abs, Real.norm_eq_abs, sq_abs, sq_abs,
    Real.sq_sqrt hb, Real.sq_sqrt (by positivity)]
  ring

/-- The normalized-frame shifted cap with the actual planar area budget.
The frame's orthonormality and its explicit Fourier evaluation are the
remaining inputs; no adjoint-norm budget is assumed. -/
theorem planar_normalized_rank_one_cap [CompleteSpace E]
    (Ω : Set Plane) (hΩ : Bornology.IsBounded Ω)
    (w : ι → Plane →₂[volume.restrict Ω] E) (hw : Orthonormal ℂ w)
    (ξ : Plane) (d : E) (hd : ‖d‖ = 1)
    (a : ι → ℝ) (b : ℝ) (hb : 0 ≤ b) (z : ι → ℂ)
    (hz : ∀ j, evaluation ((2 * Real.pi)⁻¹) (planePhase ξ) (w j) =
      (((Real.sqrt b : ℂ) * z j) / (Real.sqrt (2 * a j ^ 2) : ℂ)) • d)
    (J : Finset ι) :
    b / 2 * (∑ j ∈ J, ‖z j‖ ^ 2 / a j ^ 2) ≤ volume.real Ω / (4 * Real.pi ^ 2) := by
  have hh := planar_rank_one_bessel Ω hΩ w hw ξ d hd
    (fun j => ((Real.sqrt b : ℂ) * z j) / (Real.sqrt (2 * a j ^ 2) : ℂ)) hz J
  simpa only [normalized_coefficient_sq _ b hb, ← Finset.mul_sum] using hh

end Plane

end Polya.MultishiftFourierBessel
