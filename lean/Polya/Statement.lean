import Mathlib.Analysis.Calculus.ContDiff.Defs
import Mathlib.MeasureTheory.Measure.Haar.InnerProductSpace
import Mathlib.MeasureTheory.Integral.Bochner.Basic
import Mathlib.Analysis.SpecialFunctions.Trigonometric.Basic
import Mathlib.LinearAlgebra.FiniteDimensional.Defs
import Mathlib.Topology.Algebra.Support

/-!
# Planar Dirichlet Pólya: the statement

The target is `PlanarDirichletPolya` below:

  λ_k(Ω) ≥ 4πk / |Ω|,    k = 1, 2, ...,

for EVERY nonempty bounded open Ω ⊆ ℝ². Here λ_k is the k-th eigenvalue
of the nonnegative Friedrichs Dirichlet Laplacian -Δ, in nondecreasing
order, repeated with multiplicity. No connectedness, boundary regularity,
convexity, or simple connectivity is assumed.

This file defines a proposition; it does not prove it or assume it as an
axiom. All objects in the proposition have concrete mathlib definitions.
In particular, the eigenvalue is defined by a smooth-core min–max, not
introduced as an unspecified function with assumed spectral properties.

The mathematical justification of that definition is given below. Its
identification with the spectrum of the Friedrichs operator is NOT yet a
Lean theorem in this project. Compiling the file checks its definitions
and types, not the explanatory mathematics in these comments.
-/

noncomputable section

open MeasureTheory

namespace Polya

/-- The Euclidean plane, with its Euclidean norm and canonical Lebesgue measure.
Using `EuclideanSpace` is significant: the default norm on a plain function
space `Fin 2 → ℝ` is the supremum norm, which would give the wrong norm of
the differential in `dirichletEnergy`. -/
abbrev Plane := EuclideanSpace ℝ (Fin 2)

/-- Ordinary, unnormalized planar area.

`volume` on this Euclidean space assigns measure one to an orthonormal
unit square. For the domains in the conjecture, openness gives measurability,
nonempty openness gives positive measure, and boundedness gives finite measure.
Thus `toReal` is applied to a finite positive number. Its totalized value at
infinity is irrelevant under the stated hypotheses. -/
def area (Ω : Set Plane) : ℝ := (volume Ω).toReal

/-- The zero extensions to the plane of the real functions in C_c^∞(Ω).

Smoothness is stated as C^n for EVERY natural n. In this pinned mathlib
version, a bare `⊤` in `ContDiff` means analytic order ω, not smooth order ∞;
analytic compactly supported functions on the plane would all vanish.

`tsupport u` is the closure of {x | u x ≠ 0}. Compactness and containment
in Ω mean compact support INSIDE the open set. This definition imposes the
Dirichlet condition through a form core; it never asks for a boundary trace.
Replacing Ω by its closure, or merely imposing almost-everywhere vanishing
outside Ω, can change the Dirichlet condition on rough sets. -/
def IsTestFunction (Ω : Set Plane) (u : Plane → ℝ) : Prop :=
  (∀ n : ℕ, ContDiff ℝ n u) ∧ HasCompactSupport u ∧ tsupport u ⊆ Ω

/-- The squared L² norm, M(u) = ∫ u² dx.

On test functions the integrand is continuous with compact support, hence
integrable. If u ≠ 0, continuity makes u² positive on a nonempty open set,
so M(u) > 0. Thus pointwise independence of test functions agrees with
independence of their L² equivalence classes. -/
def mass (u : Plane → ℝ) : ℝ := ∫ x, (u x) ^ 2 ∂volume

/-- The Dirichlet energy, E(u) = ∫ |∇u|² dx, with no factor 1/2.

For a smooth real-valued function, `fderiv ℝ u x` is its actual differential
at x. Its operator norm on the EUCLIDEAN plane is exactly |∇u(x)|, by the
Riesz representation of a linear functional. Its squared norm is continuous
and compactly supported for test functions. The totalized values of `fderiv`
at nondifferentiable points and of the integral on nonintegrable functions
therefore do not enter the conjecture.

For test functions, both the function and its differential vanish outside Ω,
so these whole-plane integrals equal the corresponding integrals over Ω.
This energy corresponds to -Δ = -(∂₁² + ∂₂²), not Δ or -(1/2)Δ. -/
def dirichletEnergy (u : Plane → ℝ) : ℝ :=
  ∫ x, ‖fderiv ℝ u x‖ ^ 2 ∂volume

/-- A k-dimensional REAL linear subspace of C_c^∞(Ω).

The explicit finite-dimensionality condition records the intended meaning
of `finrank`. The conjecture only uses k ≥ 1. We quantify over every such
space, with no chosen basis, orthogonality condition, or disjoint-support
restriction. In particular, all linear combinations and their energy/mass
cross terms are included. -/
def IsTrialSpace (Ω : Set Plane) (k : ℕ)
    (V : Submodule ℝ (Plane → ℝ)) : Prop :=
  FiniteDimensional ℝ V ∧ Module.finrank ℝ V = k ∧
    ∀ u ∈ V, IsTestFunction Ω u

/-- All real upper bounds for the Rayleigh quotient on some k-dimensional
smooth trial space. The inequality also holds at u = 0, so no division by
M(0) is needed here. For k ≥ 1, equivalently, t belongs to this set iff some
such space has maximal Rayleigh quotient at most t. -/
def rayleighUpperBounds (Ω : Set Plane) (k : ℕ) : Set ℝ :=
  {t | ∃ V : Submodule ℝ (Plane → ℝ), IsTrialSpace Ω k V ∧
    ∀ u ∈ V, dirichletEnergy u ≤ t * mass u}

/-- The k-th Dirichlet variational eigenvalue, used only for nonempty bounded
open Ω and k ≥ 1.

There is no pathological real infimum in that regime. A ball inside Ω
contains k disjoint smaller balls; smooth nonzero bumps in them produce a
k-dimensional trial space. On any finite-dimensional trial space the mass
form is positive definite, so its unit sphere is compact and E/M has a finite
maximum. Thus `rayleighUpperBounds Ω k` is nonempty. Every member t is ≥ 0:
test its inequality on a nonzero vector, using M(u) > 0 and E(u) ≥ 0.
The set is therefore bounded below, and its `sInf` is the ordinary infimum.
No spectral meaning is asserted here for k = 0 or other domain classes. -/
def dirichletEigenvalue (Ω : Set Plane) (k : ℕ) : ℝ :=
  sInf (rayleighUpperBounds Ω k)

/-!
## Why this is the Friedrichs eigenvalue, with the correct multiplicities

This is a mathematical justification, not a formalized proof.

1. Close C_c^∞(Ω) in the norm (M + E)^(1/2). By definition this gives
   H₀¹(Ω); the associated closed form gives the Friedrichs Dirichlet -Δ.
   For arbitrary bounded open Ω, choose a containing ball B. Zero extension
   embeds H₀¹(Ω) into H₀¹(B). Poincaré's inequality and compactness of
   H₀¹(B) → L²(B) give positivity and compact resolvent on Ω. Hence its
   eigenvalues form 0 < λ₁ ≤ λ₂ ≤ ... → ∞, with multiplicities.

2. Courant–Fischer says λ_k = inf_{dim V = k, V ⊆ H₀¹(Ω)} max_{u ≠ 0} E/M.
   Restricting to smooth trial spaces can only increase this infimum.

3. Conversely, take the first k real L²-orthonormal eigenfunctions e_i and
   approximate each in H₀¹ by smooth compactly supported φ_i^(n). Their mass
   matrices M_n converge to I, and energy matrices K_n converge to
   diag(λ₁,...,λ_k). For large n, M_n is positive definite, so the φ_i^(n)
   are independent. Uniformly for coefficient vectors |c| = 1,

     (cᵀ K_n c)/(cᵀ M_n c) → cᵀ diag(λ₁,...,λ_k) c.

   Thus their maximal Rayleigh quotients converge to λ_k. Taking the infimum
   over smooth trial spaces gives the reverse inequality. This proves that
   `dirichletEigenvalue Ω k` is exactly the Friedrichs λ_k. The infimum need
   not be attained by a smooth compactly supported trial space.

4. Dimension k gives ONE-BASED indexing and counts eigenvalues with
   multiplicity, even if several λ_i coincide or Ω has several components.
   Real scalars do not change the usual spectrum: the complex eigenspace is
   the complexification of the real eigenspace, with the same dimension over
   its respective field. There is no factor of two in k.

## Why the constant and inequality are correct

For the symbol |ξ|² of -Δ in two dimensions, the Weyl phase-space volume is
|Ω| · |{ξ : |ξ|² ≤ E}| / (2π)² = |Ω| E / (4π).
Pólya asks for the resulting λ_k ≥ 4πk/|Ω| at EVERY k, not just asymptotically.
The inequality is weak, the coefficient is exactly 4π, and area is not
normalized to one. Under dilation by r > 0, area scales by r² and E/M by r⁻²,
so both sides have the same scaling.

Equivalently, N_≤(E) ≤ |Ω| E/(4π) for every E ≥ 0: apply the eigenvalue
bound at the last index ≤ E, and conversely evaluate the count at E = λ_k.
The strict count N_<(E) gives the same conjecture by taking E ↓ λ_k from
above. A bound stated only away from spectral thresholds needs this limit.
-/

/-- **The full planar Dirichlet Pólya conjecture.**
This is a proposition awaiting a proof, not a theorem or an axiom. -/
def PlanarDirichletPolya : Prop :=
  ∀ Ω : Set Plane, IsOpen Ω → Bornology.IsBounded Ω → Ω.Nonempty →
    ∀ k : ℕ, 1 ≤ k →
      4 * Real.pi * (k : ℝ) / area Ω ≤ dirichletEigenvalue Ω k

/-- The equivalent formulation without division or an infimum:
every k-dimensional smooth trial space contains a nonzero u with
4πk M(u) ≤ |Ω| E(u).

For each trial space, E/M attains its maximum on the mass-unit sphere.
The eigenvalue bound forces that maximum to be at least 4πk/|Ω|, producing
u. Conversely, such a u in every trial space makes 4πk/|Ω| a lower bound
for every member of `rayleighUpperBounds`, hence for its infimum.

This equivalence is explained mathematically here; a Lean theorem relating
the two propositions remains to be supplied. The spectral bridge above is
also still to be formalized. -/
def PlanarDirichletPolyaVariational : Prop :=
  ∀ Ω : Set Plane, IsOpen Ω → Bornology.IsBounded Ω → Ω.Nonempty →
    ∀ k : ℕ, 1 ≤ k →
      ∀ V : Submodule ℝ (Plane → ℝ), IsTrialSpace Ω k V →
        ∃ u : Plane → ℝ, u ∈ V ∧ u ≠ 0 ∧
          4 * Real.pi * (k : ℝ) * mass u ≤ area Ω * dirichletEnergy u

/-!
## References and formalization boundary

* Project target: `../../README.md`, "Exact target and conventions".
* M. van den Berg, R. Hempel, J. Voigt, "L¹-estimates for eigenfunctions of
  the Dirichlet Laplacian", J. Spectr. Theory 5 (2015), 829–857, p. 830,
  equation (0.1): arbitrary-open Friedrichs operator and H₀¹ form domain.
  https://doi.org/10.4171/JST/115
* Tsogtgerel Gantumur, "Spectral properties of the Laplacian on bounded
  domains", lecture notes: p. 3 (bounded Dirichlet domains and compactness),
  Theorem 15, p. 7 (Courant min–max).
  https://math.mcgill.ca/gantumur/math580f13/laplacian.pdf
* The imported mathlib source files document differentiability orders,
  Lebesgue normalization, and the totalized differential and integral.
  Exact dependency versions and reproduction commands are in `../README.md`.

Next foundational task: prove mass positivity/integrability on test functions
and nonemptiness/boundedness below of `rayleighUpperBounds`; then formalize
the smooth-core/Friedrichs bridge. None of these comments is a Lean proof.
-/

end Polya
