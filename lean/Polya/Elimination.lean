import Polya.Mechanisms

/-!
# Finite Schur elimination with the full row-density correction

All matrices and column families below are arbitrary real arrays over finite
index sets. In particular, no orthonormality is imposed on the retained rows.
The eliminated block is symmetric. Its harmonic map `T` is given explicitly,
so the coupling is `Tᵀ C` and the Schur form is `A - Tᵀ C T`.

The main theorem proves the density-defect identity, including cancellation of
an arbitrary energy shift by the actual row-norm mass identity. The final
declarations prove a finite weighted averaged variational principle directly
from spectral-coordinate Bessel bounds. No domain eigenvalue estimate, matrix
inverse, continuum limit, or Pólya bound is assumed or proved.
-/

namespace Polya.Elimination

noncomputable section

open scoped BigOperators

variable {α β κ : Type*}

/-- Squared Euclidean mass on a finite coordinate set. -/
def mass (s : Finset α) (x : α → ℝ) : ℝ := ∑ i ∈ s, x i ^ 2

/-- A matrix's real bilinear form, restricted to the displayed finite set. -/
def bilinear (s : Finset α) (C : α → α → ℝ) (x y : α → ℝ) : ℝ :=
  ∑ i ∈ s, ∑ j ∈ s, C i j * x i * y j

def quadratic (s : Finset α) (C : α → α → ℝ) (x : α → ℝ) : ℝ :=
  bilinear s C x x

/-- Multiplication by a rectangular matrix, summing over its input coordinates. -/
def applyMatrix (s : Finset α) (T : β → α → ℝ) (x : α → ℝ) : β → ℝ :=
  fun i => ∑ j ∈ s, T i j * x j

/-- Row norms of an arbitrary family of real columns. -/
def rowDensity (columns : Finset κ) (U : α → κ → ℝ) : α → ℝ :=
  fun i => Real.sqrt (∑ j ∈ columns, U i j ^ 2)

/-- Rectangular pairing `xᵀ B y`. -/
def rectangularPairing (black : Finset α) (white : Finset β)
    (B : α → β → ℝ) (x : α → ℝ) (y : β → ℝ) : ℝ :=
  ∑ i ∈ black, ∑ j ∈ white, B i j * x i * y j

/-- The actual coupling matrix `B = Tᵀ C`. -/
def couplingMatrix (white : Finset β) (C : β → β → ℝ) (T : β → α → ℝ) :
    α → β → ℝ := fun i j => ∑ k ∈ white, T k i * C k j

/-- Matrix multiplication gives the represented rectangular coupling exactly. -/
theorem coupling_pairing (black : Finset α) (white : Finset β)
    (C : β → β → ℝ) (T : β → α → ℝ) (x : α → ℝ) (y : β → ℝ) :
    rectangularPairing black white (couplingMatrix white C T) x y =
      bilinear white C (applyMatrix black T x) y := by
  unfold rectangularPairing couplingMatrix bilinear applyMatrix
  simp only [Finset.sum_mul, Finset.mul_sum]
  calc
    _ = ∑ j ∈ white, ∑ i ∈ black, ∑ k ∈ white, T k i * C k j * x i * y j :=
      Finset.sum_comm
    _ = ∑ j ∈ white, ∑ k ∈ white, ∑ i ∈ black, T k i * C k j * x i * y j := by
      apply Finset.sum_congr rfl
      intro j hj
      exact Finset.sum_comm
    _ = ∑ k ∈ white, ∑ j ∈ white, ∑ i ∈ black, T k i * C k j * x i * y j :=
      Finset.sum_comm
    _ = _ := by
      apply Finset.sum_congr rfl
      intro k hk
      apply Finset.sum_congr rfl
      intro j hj
      apply Finset.sum_congr rfl
      intro i hi
      ring

/-- Ordinary finite matrix product with the displayed intermediate coordinates. -/
def matrixProduct (middle : Finset β) (B : α → β → ℝ) (T : β → α → ℝ) :
    α → α → ℝ := fun i j => ∑ k ∈ middle, B i k * T k j

theorem product_pairing (black : Finset α) (white : Finset β)
    (B : α → β → ℝ) (T : β → α → ℝ) (x z : α → ℝ) :
    bilinear black (matrixProduct white B T) x z =
      rectangularPairing black white B x (applyMatrix black T z) := by
  unfold bilinear matrixProduct rectangularPairing applyMatrix
  simp only [Finset.sum_mul, Finset.mul_sum]
  apply Finset.sum_congr rfl
  intro i hi
  rw [Finset.sum_comm]
  apply Finset.sum_congr rfl
  intro k hk
  apply Finset.sum_congr rfl
  intro j hj
  ring

theorem mass_nonneg (s : Finset α) (x : α → ℝ) : 0 ≤ mass s x :=
  Finset.sum_nonneg fun i _ => sq_nonneg (x i)

theorem rowDensity_nonneg (columns : Finset κ) (U : α → κ → ℝ) (i : α) :
    0 ≤ rowDensity columns U i := Real.sqrt_nonneg _

theorem rowDensity_sq (columns : Finset κ) (U : α → κ → ℝ) (i : α) :
    rowDensity columns U i ^ 2 = ∑ j ∈ columns, U i j ^ 2 := by
  exact Real.sq_sqrt (Finset.sum_nonneg fun j _ => sq_nonneg (U i j))

/-- Total column mass equals the squared norm of the row-density vector.
Empty coordinate or column sets and linearly dependent columns are included. -/
theorem rowDensity_mass (rows : Finset α) (columns : Finset κ) (U : α → κ → ℝ) :
    (∑ j ∈ columns, mass rows (fun i => U i j)) = mass rows (rowDensity columns U) := by
  unfold mass
  simp_rw [rowDensity_sq]
  exact Finset.sum_comm

theorem bilinear_sub_left (s : Finset α) (C : α → α → ℝ) (x y z : α → ℝ) :
    bilinear s C (fun i => x i - y i) z = bilinear s C x z - bilinear s C y z := by
  simp only [bilinear, mul_sub, sub_mul, Finset.sum_sub_distrib]

theorem bilinear_sub_right (s : Finset α) (C : α → α → ℝ) (x y z : α → ℝ) :
    bilinear s C x (fun i => y i - z i) = bilinear s C x y - bilinear s C x z := by
  simp only [bilinear, mul_sub, Finset.sum_sub_distrib]

theorem bilinear_symmetric (s : Finset α) (C : α → α → ℝ)
    (hC : ∀ i ∈ s, ∀ j ∈ s, C i j = C j i) (x y : α → ℝ) :
    bilinear s C x y = bilinear s C y x := by
  unfold bilinear
  rw [Finset.sum_comm]
  apply Finset.sum_congr rfl
  intro i hi
  apply Finset.sum_congr rfl
  intro j hj
  rw [hC j hj i hi]
  ring

/-- Square expansion for an arbitrary symmetric finite matrix. -/
theorem quadratic_sub (s : Finset α) (C : α → α → ℝ)
    (hC : ∀ i ∈ s, ∀ j ∈ s, C i j = C j i) (x y : α → ℝ) :
    quadratic s C (fun i => x i - y i) =
      quadratic s C x - 2 * bilinear s C x y + quadratic s C y := by
  unfold quadratic
  rw [bilinear_sub_left, bilinear_sub_right, bilinear_sub_right,
    bilinear_symmetric s C hC y x]
  ring

theorem quadratic_sub_matrix (s : Finset α) (A B : α → α → ℝ) (x : α → ℝ) :
    quadratic s (fun i j => A i j - B i j) x = quadratic s A x - quadratic s B x := by
  simp only [quadratic, bilinear, sub_mul, Finset.sum_sub_distrib]

/-- The full block energy. Its matrix is
`E I + [[A, -Tᵀ C], [-C T, C]]` when `C` is symmetric. -/
def blockEnergy (black : Finset α) (white : Finset β) (E : ℝ)
    (A : α → α → ℝ) (C : β → β → ℝ) (T : β → α → ℝ)
    (x : α → ℝ) (y : β → ℝ) : ℝ :=
  E * (mass black x + mass white y) + quadratic black A x + quadratic white C y -
    2 * bilinear white C y (applyMatrix black T x)

/-- The Schur quadratic form, retaining the actual (possibly dependent) columns. -/
def schurEnergy (black : Finset α) (white : Finset β)
    (A : α → α → ℝ) (C : β → β → ℝ) (T : β → α → ℝ) (x : α → ℝ) : ℝ :=
  quadratic black A x - quadratic white C (applyMatrix black T x)

/-- Explicit Schur entries `A - (Tᵀ C) T`. -/
def schurMatrix (white : Finset β) (A : α → α → ℝ) (C : β → β → ℝ)
    (T : β → α → ℝ) : α → α → ℝ :=
  fun i j => A i j - matrixProduct white (couplingMatrix white C T) T i j

/-- The represented Schur energy equals the quadratic form of its matrix entries. -/
theorem schurEnergy_matrix_formula (black : Finset α) (white : Finset β)
    (A : α → α → ℝ) (C : β → β → ℝ) (T : β → α → ℝ) (x : α → ℝ) :
    schurEnergy black white A C T x = quadratic black (schurMatrix white A C T) x := by
  unfold schurEnergy schurMatrix
  rw [quadratic_sub_matrix]
  unfold quadratic
  rw [product_pairing, coupling_pairing]

/-- Identification with the ordinary finite block-matrix quadratic energy. -/
theorem blockEnergy_matrix_formula (black : Finset α) (white : Finset β) (E : ℝ)
    (A : α → α → ℝ) (C : β → β → ℝ) (T : β → α → ℝ)
    (hC : ∀ i ∈ white, ∀ j ∈ white, C i j = C j i) (x : α → ℝ) (y : β → ℝ) :
    blockEnergy black white E A C T x y =
      E * (mass black x + mass white y) + quadratic black A x + quadratic white C y -
        2 * rectangularPairing black white (couplingMatrix white C T) x y := by
  rw [coupling_pairing, bilinear_symmetric white C hC (applyMatrix black T x) y]
  rfl

/-- Finite block square completion, with an arbitrary energy shift. -/
theorem block_square_completion (black : Finset α) (white : Finset β) (E : ℝ)
    (A : α → α → ℝ) (C : β → β → ℝ) (T : β → α → ℝ)
    (hC : ∀ i ∈ white, ∀ j ∈ white, C i j = C j i) (x : α → ℝ) (y : β → ℝ) :
    blockEnergy black white E A C T x y =
      E * (mass black x + mass white y) + schurEnergy black white A C T x +
        quadratic white C (fun i => y i - applyMatrix black T x i) := by
  rw [quadratic_sub white C hC]
  unfold blockEnergy schurEnergy
  ring

/-- Column residual after the same elimination applied to every column. -/
def columnResidual (black : Finset α) (T : β → α → ℝ)
    (X : α → κ → ℝ) (Y : β → κ → ℝ) : β → κ → ℝ :=
  fun i j => Y i j - applyMatrix black T (fun k => X k j) i

/-- Density residual: elimination is applied to the row norms themselves.
It is not the row norm of `columnResidual`. -/
def densityResidual (black : Finset α) (columns : Finset κ) (T : β → α → ℝ)
    (X : α → κ → ℝ) (Y : β → κ → ℝ) : β → ℝ :=
  fun i => rowDensity columns Y i - applyMatrix black T (rowDensity columns X) i

def densityDefect (black : Finset α) (white : Finset β) (columns : Finset κ) (E : ℝ)
    (A : α → α → ℝ) (C : β → β → ℝ) (T : β → α → ℝ)
    (X : α → κ → ℝ) (Y : β → κ → ℝ) : ℝ :=
  (∑ j ∈ columns, blockEnergy black white E A C T (fun i => X i j) (fun i => Y i j)) -
    blockEnergy black white E A C T (rowDensity columns X) (rowDensity columns Y)

/-- Exact finite Schur density-defect identity with its full signed correction.
No positivity, orthonormality, spectral cutoff, or eigenvector hypothesis is needed. -/
theorem density_defect_schur_identity (black : Finset α) (white : Finset β)
    (columns : Finset κ) (E : ℝ) (A : α → α → ℝ) (C : β → β → ℝ)
    (T : β → α → ℝ) (hC : ∀ i ∈ white, ∀ j ∈ white, C i j = C j i)
    (X : α → κ → ℝ) (Y : β → κ → ℝ) :
    densityDefect black white columns E A C T X Y =
      ((∑ j ∈ columns, schurEnergy black white A C T (fun i => X i j)) -
        schurEnergy black white A C T (rowDensity columns X)) +
      (∑ j ∈ columns, quadratic white C (fun i => columnResidual black T X Y i j)) -
        quadratic white C (densityResidual black columns T X Y) := by
  unfold densityDefect densityResidual columnResidual
  simp_rw [block_square_completion black white E A C T hC]
  simp only [Finset.sum_add_distrib, ← Finset.mul_sum,
    rowDensity_mass]
  ring

/-- The density-defect identity written with the actual Schur matrix entries. -/
theorem density_defect_schur_matrix_identity (black : Finset α) (white : Finset β)
    (columns : Finset κ) (E : ℝ) (A : α → α → ℝ) (C : β → β → ℝ)
    (T : β → α → ℝ) (hC : ∀ i ∈ white, ∀ j ∈ white, C i j = C j i)
    (X : α → κ → ℝ) (Y : β → κ → ℝ) :
    densityDefect black white columns E A C T X Y =
      ((∑ j ∈ columns, quadratic black (schurMatrix white A C T) (fun i => X i j)) -
        quadratic black (schurMatrix white A C T) (rowDensity columns X)) +
      (∑ j ∈ columns, quadratic white C (fun i => columnResidual black T X Y i j)) -
        quadratic white C (densityResidual black columns T X Y) := by
  rw [density_defect_schur_identity black white columns E A C T hC]
  simp_rw [schurEnergy_matrix_formula]

/-- The density defect is independent of the energy shift because row norms
retain the complete column mass. -/
theorem density_defect_shift_invariant (black : Finset α) (white : Finset β)
    (columns : Finset κ) (E F : ℝ) (A : α → α → ℝ) (C : β → β → ℝ)
    (T : β → α → ℝ) (hC : ∀ i ∈ white, ∀ j ∈ white, C i j = C j i)
    (X : α → κ → ℝ) (Y : β → κ → ℝ) :
    densityDefect black white columns E A C T X Y =
      densityDefect black white columns F A C T X Y := by
  rw [density_defect_schur_identity black white columns E A C T hC,
    density_defect_schur_identity black white columns F A C T hC]

/-- Positive part of a finite weighted spectral Rayleigh sum is bounded by
the weighted positive spectrum. No normalization of these weights is needed. -/
theorem positivePart_rayleigh_le (s : Finset α) (eigenvalue w : α → ℝ)
    (hw : ∀ i ∈ s, 0 ≤ w i) :
    max (∑ i ∈ s, eigenvalue i * w i) 0 ≤ ∑ i ∈ s, max (eigenvalue i) 0 * w i := by
  apply max_le
  · exact Finset.sum_le_sum fun i hi =>
      mul_le_mul_of_nonneg_right (le_max_left (eigenvalue i) 0) (hw i hi)
  · exact Finset.sum_nonneg fun i hi =>
      mul_nonneg (le_max_right (eigenvalue i) 0) (hw i hi)

/-- Finite weighted averaged variational principle in spectral coordinates.
The input is the coordinate Bessel bound, not the desired trace inequality.
The spectrum may have either sign and the samples need not be orthogonal. -/
theorem finite_weighted_frame_avp (spectrum : Finset α) (samples : Finset κ)
    (eigenvalue : α → ℝ) (U : α → κ → ℝ) (weight : κ → ℝ)
    (hw : ∀ j ∈ samples, 0 ≤ weight j)
    (hBessel : ∀ i ∈ spectrum, (∑ j ∈ samples, weight j * U i j ^ 2) ≤ 1) :
    (∑ j ∈ samples, weight j * max (∑ i ∈ spectrum, eigenvalue i * U i j ^ 2) 0) ≤
      ∑ i ∈ spectrum, max (eigenvalue i) 0 := by
  calc
    _ ≤ ∑ j ∈ samples, weight j * (∑ i ∈ spectrum, max (eigenvalue i) 0 * U i j ^ 2) := by
      apply Finset.sum_le_sum
      intro j hj
      exact mul_le_mul_of_nonneg_left
        (positivePart_rayleigh_le spectrum eigenvalue (fun i => U i j ^ 2)
          (fun i _ => sq_nonneg (U i j))) (hw j hj)
    _ = ∑ i ∈ spectrum, max (eigenvalue i) 0 * (∑ j ∈ samples, weight j * U i j ^ 2) := by
      simp only [Finset.mul_sum]
      rw [Finset.sum_comm]
      apply Finset.sum_congr rfl
      intro i hi
      apply Finset.sum_congr rfl
      intro j hj
      ring
    _ ≤ ∑ i ∈ spectrum, max (eigenvalue i) 0 := by
      apply Finset.sum_le_sum
      intro i hi
      simpa using mul_le_mul_of_nonneg_left (hBessel i hi) (le_max_right (eigenvalue i) 0)

/-- The unweighted finite-frame form of the averaged variational principle. -/
theorem finite_frame_avp (spectrum : Finset α) (samples : Finset κ)
    (eigenvalue : α → ℝ) (U : α → κ → ℝ)
    (hBessel : ∀ i ∈ spectrum, (∑ j ∈ samples, U i j ^ 2) ≤ 1) :
    (∑ j ∈ samples, max (∑ i ∈ spectrum, eigenvalue i * U i j ^ 2) 0) ≤
      ∑ i ∈ spectrum, max (eigenvalue i) 0 := by
  simpa using finite_weighted_frame_avp spectrum samples eigenvalue U (fun _ => 1)
    (fun _ _ => by norm_num) (by simpa using hBessel)

end

end Polya.Elimination
