import Mathlib.Analysis.InnerProductSpace.Adjoint
import Mathlib.Analysis.InnerProductSpace.Orthonormal
import Mathlib.Analysis.SpecialFunctions.Sqrt
import Mathlib.Tactic

/-!
# Common-shift frames on an explicit operator domain

This module proves Hilbert-space frame orthonormality from operator, gauge,
and eigenspace-compression hypotheses. The operator domain is a submodule S
of the ambient inner-product space: the operators map S into the ambient
space and are not assumed to be bounded everywhere-defined Hilbert operators.

The parameter a i is any nonzero real number, including either sign.
Tied parameters are treated through the underlying base-vector pairings;
orthonormality of the energy vectors is a conclusion.

The bounded evaluation map in the final theorems has images in one common
direction. Bessel therefore supplies a single adjoint-direction norm budget.

For the Dirichlet application, the intended objects are S = Dom H,
A = H + t, P = -i θ·∇, T u = (D u, sqrt t * u), and plane-wave gauges.
Their Sobolev/Friedrichs realization, zero-extension Fourier evaluation,
and exact area budget are not formalized by this abstract module.
Mathlib's complex inner product is conjugate-linear in its first argument.
-/

namespace Polya.MultishiftFrame

noncomputable section

open scoped BigOperators

variable {E F V ι : Type*}
variable [DecidableEq ι]
variable [NormedAddCommGroup E] [InnerProductSpace ℂ E]
variable [NormedAddCommGroup F] [InnerProductSpace ℂ F]
variable [NormedAddCommGroup V] [InnerProductSpace ℂ V]

local notation "⟪" x ", " y "⟫" => inner ℂ x y

/-- A domain-preserving multiplier has zero commutator pairing inside each
eigenspace, without a simplicity hypothesis or a boundedness hypothesis on A. -/
theorem eigenspace_commutator_inner_zero {S : Submodule ℂ E}
    (A : S →ₗ[ℂ] E) (B : E →ₗ[ℂ] E) (G : S →ₗ[ℂ] S)
    (hA : ∀ x y : S, ⟪A x, (y : E)⟫ = ⟪(x : E), A y⟫)
    (hG : ∀ x : S, B (x : E) = (G x : E))
    (u v : S) (eigenvalue : ℝ)
    (hu : A u = (eigenvalue : ℂ) • (u : E))
    (hv : A v = (eigenvalue : ℂ) • (v : E)) :
    ⟪(u : E), A (G v) - B (A v)⟫ = 0 := by
  rw [inner_sub_right, ← hA u (G v), hu, hv, map_smul, inner_smul_left,
    inner_smul_right, Complex.conj_ofReal, hG v, sub_self]

/-- If a nonzero scalar multiple of momentum is the commutator, its entire
equal-eigenvalue compression vanishes, including off-diagonal entries. -/
theorem eigenspace_momentum_inner_zero {S : Submodule ℂ E}
    (A P : S →ₗ[ℂ] E) (B : E →ₗ[ℂ] E) (G : S →ₗ[ℂ] S)
    (hA : ∀ x y : S, ⟪A x, (y : E)⟫ = ⟪(x : E), A y⟫)
    (hG : ∀ x : S, B (x : E) = (G x : E))
    (u v : S) (eigenvalue : ℝ) (γ : ℂ) (hγ : γ ≠ 0)
    (hu : A u = (eigenvalue : ℂ) • (u : E))
    (hv : A v = (eigenvalue : ℂ) • (v : E))
    (hcomm : A (G v) - B (A v) = γ • P v) :
    ⟪(u : E), P v⟫ = 0 := by
  have h := eigenspace_commutator_inner_zero A B G hA hG u v eigenvalue hu hv
  rw [hcomm, inner_smul_right] at h
  exact (mul_eq_zero.mp h).resolve_left hγ

/-- Operator and gauge hypotheses before frame orthonormality is established.
The index may include both an eigenfunction index and a modulation sign. -/
structure GaugeData (S : Submodule ℂ E) where
  A : S →ₗ[ℂ] E
  P : S →ₗ[ℂ] E
  T : S →ₗ[ℂ] F
  U : ℝ → E ≃ₗᵢ[ℂ] E
  u : ι → S
  v : ι → S
  a : ι → ℝ
  parameter_ne_zero : ∀ i, a i ≠ 0
  symmetric_A : ∀ x y : S, ⟪A x, (y : E)⟫ = ⟪(x : E), A y⟫
  symmetric_P : ∀ x y : S, ⟪P x, (y : E)⟫ = ⟪(x : E), P y⟫
  energy : ∀ x y : S, ⟪T x, T y⟫ = ⟪(x : E), A y⟫
  generalized_eigenvector : ∀ i, A (v i) = ((2 * a i : ℝ) : ℂ) • P (v i)
  modulation : ∀ i, (v i : E) = U (a i) (u i : E)
  covariance : ∀ i,
    P (v i) = U (a i) (P (u i) + (a i : ℂ) • (u i : E))
  tied_base_inner : ∀ i j, a i = a j →
    ⟪(u i : E), (u j : E)⟫ = if i = j then 1 else 0
  tied_compression : ∀ i j, a i = a j → ⟪(u i : E), P (u j)⟫ = 0

variable {S : Submodule ℂ E} (g : GaugeData (F := F) (ι := ι) S)

/-- Distinct real parameters force orthogonality of the actual energy vectors. -/
theorem energy_inner_zero_of_parameter_ne (i j : ι) (hij : g.a i ≠ g.a j) :
    ⟪g.T (g.v i), g.T (g.v j)⟫ = 0 := by
  have h := g.symmetric_A (g.v i) (g.v j)
  rw [g.generalized_eigenvector i, g.generalized_eigenvector j] at h
  simp only [inner_smul_left, inner_smul_right, Complex.conj_ofReal] at h
  rw [g.symmetric_P] at h
  have hz : ⟪(g.v i : E), g.P (g.v j)⟫ = 0 := by
    by_contra hz
    have hc := mul_right_cancel₀ hz h
    have hr : 2 * g.a i = 2 * g.a j := Complex.ofReal_injective hc
    exact hij (by linarith)
  rw [g.energy, g.generalized_eigenvector j, inner_smul_right, hz, mul_zero]

/-- Covariance and compressed momentum determine all tied-parameter pairings. -/
theorem tied_momentum_inner (i j : ι) (ha : g.a i = g.a j) :
    ⟪(g.v i : E), g.P (g.v j)⟫ =
      (g.a j : ℂ) * (if i = j then 1 else 0) := by
  rw [g.modulation i, g.covariance j, ha, (g.U (g.a j)).inner_map_map]
  rw [inner_add_right, inner_smul_right, g.tied_compression i j ha, zero_add,
    g.tied_base_inner i j ha]

/-- The complete Gram matrix includes both distinct and repeated parameters. -/
theorem energy_gram (i j : ι) :
    ⟪g.T (g.v i), g.T (g.v j)⟫ =
      if i = j then ((2 * (g.a i) ^ 2 : ℝ) : ℂ) else 0 := by
  classical
  by_cases hij : i = j
  · subst j
    rw [g.energy, g.generalized_eigenvector i, inner_smul_right,
      tied_momentum_inner g i i rfl]
    simp only [ite_true, mul_one]
    push_cast
    ring
  · rw [if_neg hij]
    by_cases ha : g.a i = g.a j
    · rw [g.energy, g.generalized_eigenvector j, inner_smul_right,
        tied_momentum_inner g i j ha, if_neg hij, mul_zero, mul_zero]
    · exact energy_inner_zero_of_parameter_ne g i j ha

theorem energy_norm (i : ι) :
    ‖g.T (g.v i)‖ = Real.sqrt (2 * (g.a i) ^ 2) := by
  rw [norm_eq_sqrt_re_inner (𝕜 := ℂ), energy_gram g]
  simp only [ite_true]
  rfl

theorem normalization_pos (i : ι) : 0 < Real.sqrt (2 * (g.a i) ^ 2) := by
  apply Real.sqrt_pos.2
  exact mul_pos (by norm_num) (sq_pos_of_ne_zero (g.parameter_ne_zero i))

/-- Normalization by the positive energy norm; signed parameters cause no change. -/
def frame (i : ι) : F :=
  (((Real.sqrt (2 * (g.a i) ^ 2))⁻¹ : ℝ) : ℂ) • g.T (g.v i)

/-- Joint orthonormality is derived from the operator and gauge data. -/
theorem orthonormal_frame : Orthonormal ℂ (frame g) := by
  constructor
  · intro i
    rw [frame, norm_smul, Complex.norm_real, Real.norm_eq_abs, abs_of_nonneg (le_of_lt
      (inv_pos.2 (normalization_pos g i))), energy_norm g]
    exact inv_mul_cancel₀ (ne_of_gt (normalization_pos g i))
  · intro i j hij
    simp only [frame, inner_smul_left, inner_smul_right, energy_gram g,
      if_neg hij, mul_zero]

section Evaluation

variable [CompleteSpace F] [CompleteSpace V]

omit [DecidableEq ι] in
/-- A rank-one image uses one adjoint-direction norm budget, independent of the
dimension of the evaluation space. This is actual Hilbert-space Bessel. -/
theorem rank_one_bessel {w : ι → F} (hw : Orthonormal ℂ w)
    (L : F →L[ℂ] V) (d : V) (hd : ‖d‖ = 1)
    (c : ι → ℂ) (hc : ∀ i, L (w i) = c i • d) (s : Finset ι) :
    ∑ i ∈ s, ‖c i‖ ^ 2 ≤ ‖L.adjoint d‖ ^ 2 := by
  have h := hw.sum_inner_products_le (L.adjoint d) (s := s)
  convert h using 1
  apply Finset.sum_congr rfl
  intro i hi
  rw [L.adjoint_inner_right, hc i, inner_smul_left, inner_self_eq_norm_sq_to_K]
  simp [hd]

theorem normalized_coefficient_sq (a : ℝ) (c : ℂ) :
    ‖(((Real.sqrt (2 * a ^ 2))⁻¹ : ℝ) : ℂ) * c‖ ^ 2 =
      ‖c‖ ^ 2 / (2 * a ^ 2) := by
  rw [norm_mul, mul_pow, Complex.norm_real, Real.norm_eq_abs, sq_abs, inv_pow,
    Real.sq_sqrt (by positivity)]
  ring

/-- Bessel with the normalization factor derived from the gauge energy Gram
matrix. The hypothesis concerns evaluation of unnormalized energy vectors. -/
theorem gauge_rank_one_bessel (L : F →L[ℂ] V) (d : V) (hd : ‖d‖ = 1)
    (c : ι → ℂ) (hc : ∀ i, L (g.T (g.v i)) = c i • d) (s : Finset ι) :
    ∑ i ∈ s, ‖c i‖ ^ 2 / (2 * (g.a i) ^ 2) ≤ ‖L.adjoint d‖ ^ 2 := by
  have h := rank_one_bessel (orthonormal_frame g) L d hd
    (fun i => (((Real.sqrt (2 * (g.a i) ^ 2))⁻¹ : ℝ) : ℂ) * c i)
    (fun i => by rw [frame, map_smul, hc i, smul_smul]) s
  simpa only [normalized_coefficient_sq] using h

/-- The common-factor cap. In Fourier application b = |ξ|²+t;
the adjoint-direction budget is separately realized as A/(4π²). -/
theorem gauge_rank_one_cap (L : F →L[ℂ] V) (d : V) (hd : ‖d‖ = 1)
    (b M : ℝ) (hb : 0 ≤ b) (c : ι → ℂ)
    (hc : ∀ i, L (g.T (g.v i)) = ((Real.sqrt b : ℂ) * c i) • d)
    (hbudget : ‖L.adjoint d‖ ^ 2 ≤ M) (s : Finset ι) :
    b / 2 * (∑ i ∈ s, ‖c i‖ ^ 2 / (g.a i) ^ 2) ≤ M := by
  have h := (gauge_rank_one_bessel g L d hd
    (fun i => (Real.sqrt b : ℂ) * c i) hc s).trans hbudget
  have hcoeff : ∀ i, ‖(Real.sqrt b : ℂ) * c i‖ ^ 2 /
      (2 * (g.a i) ^ 2) = b / 2 * (‖c i‖ ^ 2 / (g.a i) ^ 2) := by
    intro i
    rw [norm_mul, mul_pow, Complex.norm_real, Real.norm_eq_abs, sq_abs, Real.sq_sqrt hb]
    ring
  simpa only [hcoeff, ← Finset.mul_sum] using h

/-- The cap with the spectral denominator identified from the parameter square. -/
theorem gauge_spectral_cap (L : F →L[ℂ] V) (d : V) (hd : ‖d‖ = 1)
    (b M t : ℝ) (hb : 0 ≤ b) (eigenvalue : ι → ℝ)
    (hsquare : ∀ i, (g.a i) ^ 2 = eigenvalue i + t) (c : ι → ℂ)
    (hc : ∀ i, L (g.T (g.v i)) = ((Real.sqrt b : ℂ) * c i) • d)
    (hbudget : ‖L.adjoint d‖ ^ 2 ≤ M) (s : Finset ι) :
    b / 2 * (∑ i ∈ s, ‖c i‖ ^ 2 / (eigenvalue i + t)) ≤ M := by
  simpa only [hsquare] using gauge_rank_one_cap g L d hd b M hb c hc hbudget s

end Evaluation

end

end Polya.MultishiftFrame
