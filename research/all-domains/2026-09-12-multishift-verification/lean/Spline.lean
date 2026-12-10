import MultishiftAudit.Interval
import Mathlib.Algebra.Order.Floor.Ring
import Mathlib.Data.Finset.Max

/-!
# Concrete finite affine splines and their endpoint/knot enclosures

The interpolant below uses integer floor and the actual finite array entries,
clamped to the first and last entry outside the grid. The finite-minimum
result proves the endpoint-and-interior-knot enclosure; it does not assume
that enclosure. Integer-loop implementation and full leaf replay are separate.
-/

noncomputable section
open Set

namespace Polya.MultishiftSpline

def cell (a : ℤ → ℝ) (k : ℤ) (x : ℝ) : ℝ :=
  (1-(x-(k:ℝ)))*a k + (x-(k:ℝ))*a (k+1)

def gridSpline (a : ℤ → ℝ) (x : ℝ) : ℝ := cell a ⌊x⌋ x

theorem cell_affine (a : ℤ → ℝ) (k : ℤ) (x : ℝ) :
    cell a k x = (a (k+1)-a k)*x + ((k:ℝ)+1)*a k-(k:ℝ)*a (k+1) := by
  unfold cell
  ring

theorem gridSpline_integer (a : ℤ → ℝ) (k : ℤ) : gridSpline a (k:ℝ) = a k := by
  simp [gridSpline, cell]

/-- Both endpoints of a closed grid cell are included; the upper endpoint
uses the next cell in the floor-based evaluator but gives the same value. -/
theorem gridSpline_on_cell (a : ℤ → ℝ) {k : ℤ} {x : ℝ}
    (hk : (k:ℝ) ≤ x) (hx : x ≤ (k:ℝ)+1) : gridSpline a x = cell a k x := by
  by_cases hlt : x < (k:ℝ)+1
  · have hf : ⌊x⌋ = k := Int.floor_eq_iff.mpr ⟨hk, hlt⟩
    simp [gridSpline, hf]
  · have he : x = ((k+1:ℤ):ℝ) := by push_cast; linarith
    rw [he, gridSpline_integer]
    unfold cell
    push_cast
    ring

theorem cell_lower (a : ℤ → ℝ) (k : ℤ) {l x u c : ℝ}
    (hlx : l ≤ x) (hxu : x ≤ u) (hl : c ≤ cell a k l) (hu : c ≤ cell a k u) :
    c ≤ cell a k x := by
  have hh := Polya.MultishiftInterval.affine_interval_extrema
    (a := a (k+1)-a k) (b := ((k:ℝ)+1)*a k-(k:ℝ)*a (k+1)) hlx hxu
  have he (y : ℝ) : cell a k y =
      (a (k+1)-a k)*y + (((k:ℝ)+1)*a k-(k:ℝ)*a (k+1)) := by
    rw [cell_affine]
    ring
  rw [← he l, ← he u, ← he x] at hh
  exact (le_min hl hu).trans hh.1

/-- Checking the two interval endpoints and every contained integer knot
proves a lower bound throughout the interval. -/
theorem gridSpline_lower (a : ℤ → ℝ) {l x u c : ℝ}
    (hlx : l ≤ x) (hxu : x ≤ u)
    (hl : c ≤ gridSpline a l) (hu : c ≤ gridSpline a u)
    (hknots : ∀ k : ℤ, l ≤ (k:ℝ) → (k:ℝ) ≤ u → c ≤ a k) :
    c ≤ gridSpline a x := by
  let k : ℤ := ⌊x⌋
  have hkx : (k:ℝ) ≤ x := Int.floor_le x
  have hxk : x < (k:ℝ)+1 := Int.lt_floor_add_one x
  let L : ℝ := max l (k:ℝ)
  let U : ℝ := min u ((k:ℝ)+1)
  have hLx : L ≤ x := max_le hlx hkx
  have hxU : x ≤ U := le_min hxu hxk.le
  have hkL : (k:ℝ) ≤ L := le_max_right _ _
  have hUk : U ≤ (k:ℝ)+1 := min_le_right _ _
  have hLk : L ≤ (k:ℝ)+1 := hLx.trans hxk.le
  have hkU : (k:ℝ) ≤ U := hkx.trans hxU
  have hL : c ≤ gridSpline a L := by
    rcases le_total l (k:ℝ) with h | h
    · have hh := hknots k h (hkx.trans hxu)
      simpa [L, max_eq_right h, gridSpline_integer] using hh
    · simpa [L, max_eq_left h] using hl
  have hU : c ≤ gridSpline a U := by
    rcases le_total u ((k:ℝ)+1) with h | h
    · simpa [U, min_eq_left h] using hu
    · have hleft : l ≤ ((k+1:ℤ):ℝ) := by push_cast; linarith
      have hright : ((k+1:ℤ):ℝ) ≤ u := by push_cast; exact h
      have hh := hknots (k+1) hleft hright
      have he : (k:ℝ)+1 = ((k+1:ℤ):ℝ) := by push_cast; rfl
      have hg := (congrArg (gridSpline a) he).trans (gridSpline_integer a (k+1))
      change c ≤ gridSpline a (min u ((k:ℝ)+1))
      rw [min_eq_right h, hg]
      exact hh
  rw [gridSpline_on_cell a hkL hLk] at hL
  rw [gridSpline_on_cell a hkU hUk] at hU
  rw [gridSpline_on_cell a hkx hxk.le]
  exact cell_lower a k hLx hxU hL hU

/-- An array is extended constantly beyond its final index n. Missing array
entries use Nat's default zero; the actual witness separately verifies its
array dimensions, so all indices 0,...,n are in bounds there. -/
def gridValue (row : Array Nat) (n : ℕ) (D : ℝ) (k : ℤ) : ℝ :=
  (row[min n k.toNat]! : ℝ)/D

def rowSpline (row : Array Nat) (n : ℕ) (D x : ℝ) : ℝ :=
  gridSpline (gridValue row n D) x

theorem rowSpline_nonneg (row : Array Nat) (n : ℕ) {D : ℝ} (hD : 0 ≤ D) (x : ℝ) :
    0 ≤ rowSpline row n D x := by
  have hfrac : 0 ≤ x-(⌊x⌋:ℝ) := sub_nonneg.mpr (Int.floor_le x)
  have hcomp : 0 ≤ 1-(x-(⌊x⌋:ℝ)) := by have hh := Int.lt_floor_add_one x; linarith
  have hv (k : ℤ) : 0 ≤ gridValue row n D k :=
    div_nonneg (Nat.cast_nonneg _) hD
  unfold rowSpline gridSpline cell
  exact add_nonneg (mul_nonneg hcomp (hv _)) (mul_nonneg hfrac (hv _))

theorem gridValue_nat (row : Array Nat) {n k : ℕ} (D : ℝ) (hk : k ≤ n) :
    gridValue row n D (k:ℤ) = (row[k]! : ℝ)/D := by
  simp [gridValue, min_eq_right hk]

theorem gridValue_tail (row : Array Nat) {n : ℕ} (D : ℝ) {k : ℤ} (hk : (n:ℤ) ≤ k) :
    gridValue row n D k = (row[n]! : ℝ)/D := by
  have hkn : n ≤ k.toNat := by omega
  simp [gridValue, min_eq_left hkn]

theorem gridValue_left (row : Array Nat) (n : ℕ) (D : ℝ) {k : ℤ} (hk : k ≤ 0) :
    gridValue row n D k = (row[0]! : ℝ)/D := by
  have hkn : k.toNat = 0 := by omega
  simp [gridValue, hkn]

theorem rowSpline_left (row : Array Nat) (n : ℕ) (D : ℝ) {x : ℝ} (hx : x ≤ 0) :
    rowSpline row n D x = (row[0]! : ℝ)/D := by
  by_cases hzero : x = 0
  · subst x
    simp [rowSpline, gridSpline, cell, gridValue]
  · have hxneg : x < 0 := lt_of_le_of_ne hx hzero
    have hk : ⌊x⌋ < 0 := Int.floor_lt.mpr (by simpa using hxneg)
    unfold rowSpline gridSpline cell
    rw [gridValue_left row n D (by omega : ⌊x⌋ ≤ 0),
      gridValue_left row n D (by omega : ⌊x⌋+1 ≤ 0)]
    ring

theorem rowSpline_tail (row : Array Nat) (n : ℕ) (D : ℝ) {x : ℝ} (hx : (n:ℝ) ≤ x) :
    rowSpline row n D x = (row[n]! : ℝ)/D := by
  have hk : (n:ℤ) ≤ ⌊x⌋ := Int.le_floor.mpr (by exact_mod_cast hx)
  unfold rowSpline gridSpline cell
  rw [gridValue_tail row D hk, gridValue_tail row D (by omega : (n:ℤ) ≤ ⌊x⌋+1)]
  ring

theorem rowSpline_zero_tail (row : Array Nat) (n : ℕ) (D : ℝ)
    (hzero : row[n]! = 0) {x : ℝ} (hx : (n:ℝ) ≤ x) : rowSpline row n D x = 0 := by
  rw [rowSpline_tail row n D hx, hzero]
  simp

theorem rowSpline_knots (row : Array Nat) {n k : ℕ} (D : ℝ) (hk : k ≤ n) :
    rowSpline row n D (k:ℝ) = (row[k]! : ℝ)/D := by
  have hh := gridSpline_integer (gridValue row n D) (k:ℤ)
  simpa [rowSpline, gridValue_nat row D hk] using hh

/-- Only the finitely many actual knots 0,...,n need to be checked. For knots
past the support interval, the right endpoint supplies the constant-tail
bound. The interval's lower endpoint is nonnegative, as in the certificate. -/
theorem rowSpline_lower (row : Array Nat) (n : ℕ) (D : ℝ) {l x u c : ℝ}
    (hl0 : 0 ≤ l) (hlx : l ≤ x) (hxu : x ≤ u)
    (hl : c ≤ rowSpline row n D l) (hu : c ≤ rowSpline row n D u)
    (hknots : ∀ k : ℕ, k ≤ n → l ≤ (k:ℝ) → (k:ℝ) ≤ u → c ≤ (row[k]! : ℝ)/D) :
    c ≤ rowSpline row n D x := by
  apply gridSpline_lower (gridValue row n D) hlx hxu hl hu
  intro k hkl hku
  have hk0 : (0:ℤ) ≤ k := by exact_mod_cast (hl0.trans hkl)
  by_cases hkn : k.toNat ≤ n
  · have he : (k.toNat:ℝ) = (k:ℝ) := by exact_mod_cast (Int.toNat_of_nonneg hk0)
    have hh := hknots k.toNat hkn (by simpa [he] using hkl) (by simpa [he] using hku)
    simpa [gridValue, min_eq_right hkn] using hh
  · have hnk : (n:ℤ) ≤ k := by omega
    have hnkr : (n:ℝ) ≤ (k:ℝ) := by exact_mod_cast hnk
    have hnu : (n:ℝ) ≤ u := hnkr.trans hku
    have hh : c ≤ (row[n]! : ℝ)/D := by simpa [rowSpline_tail row n D hnu] using hu
    simpa [gridValue_tail row D hnk] using hh

def samples (row : Array Nat) (n : ℕ) (D l u : ℝ) : Finset ℝ := by
  classical
  exact insert (rowSpline row n D l) (insert (rowSpline row n D u)
    (((Finset.range (n+1)).filter (fun k : ℕ => l ≤ (k:ℝ) ∧ (k:ℝ) ≤ u)).image
      (fun k : ℕ => (row[k]! : ℝ)/D)))

theorem samples_nonempty (row : Array Nat) (n : ℕ) (D l u : ℝ) :
    (samples row n D l u).Nonempty := by
  classical
  exact Finset.insert_nonempty _ _

def sampleMinimum (row : Array Nat) (n : ℕ) (D l u : ℝ) : ℝ :=
  (samples row n D l u).min' (samples_nonempty row n D l u)

/-- Concrete finite minimum: the two evaluated endpoints and all stored
knots lying in the interval, with both boundary knots included. -/
theorem sampleMinimum_correct (row : Array Nat) (n : ℕ) (D : ℝ) {l x u : ℝ}
    (hl0 : 0 ≤ l) (hlx : l ≤ x) (hxu : x ≤ u) :
    sampleMinimum row n D l u ≤ rowSpline row n D x := by
  classical
  apply rowSpline_lower row n D hl0 hlx hxu
  · apply Finset.min'_le
    simp [samples]
  · apply Finset.min'_le
    simp [samples]
  · intro k hkn hkl hku
    apply Finset.min'_le
    apply Finset.mem_insert_of_mem
    apply Finset.mem_insert_of_mem
    apply Finset.mem_image_of_mem
    exact Finset.mem_filter.mpr ⟨Finset.mem_range.mpr (by omega), ⟨hkl, hku⟩⟩

theorem gridSpline_rational (a : ℤ → ℝ) (X S : ℤ) (hS : 0 < S) :
    gridSpline a ((X:ℝ)/(S:ℝ)) =
      (1-((X%S:ℤ):ℝ)/(S:ℝ))*a (X/S) + ((X%S:ℤ):ℝ)/(S:ℝ)*a (X/S+1) := by
  have hf : ⌊(X:ℝ)/(S:ℝ)⌋ = X/S := by
    rw [Int.floor_div_cast_of_nonneg hS.le, Int.floor_intCast]
  have hs : (S:ℝ) ≠ 0 := by exact_mod_cast (ne_of_gt hS)
  have hdecomp : ((X%S:ℤ):ℝ)+(S:ℝ)*((X/S:ℤ):ℝ) = (X:ℝ) := by
    exact_mod_cast (Int.emod_add_mul_ediv X S)
  have hfrac : (X:ℝ)/(S:ℝ)-((X/S:ℤ):ℝ) = ((X%S:ℤ):ℝ)/(S:ℝ) := by
    apply (eq_div_iff hs).2
    field_simp
    nlinarith
  unfold gridSpline cell
  rw [hf, hfrac]

/-- Exact evaluator at any rational coordinate, including tails and knots.
All knot accesses and the cell index are concrete array/integer operations. -/
theorem rowSpline_rational_numerator (row : Array Nat) (n : ℕ) (D : ℝ)
    (X S : ℤ) (hS : 0 < S) (hD : D ≠ 0) :
    rowSpline row n D ((X:ℝ)/(S:ℝ)) =
      (((row[min n (X/S).toNat]! : ℝ) * ((S:ℝ)-((X%S:ℤ):ℝ))) +
        (row[min n (X/S+1).toNat]! : ℝ)*((X%S:ℤ):ℝ)) / (D*(S:ℝ)) := by
  unfold rowSpline
  rw [gridSpline_rational _ X S hS]
  unfold gridValue
  have hs : (S:ℝ) ≠ 0 := by exact_mod_cast (ne_of_gt hS)
  field_simp

def physicalSpline (row : Array Nat) (n : ℕ) (D N r : ℝ) : ℝ :=
  rowSpline row n D (N*r)

theorem physicalSpline_left (row : Array Nat) (n : ℕ) (D : ℝ) {N r : ℝ}
    (hN : 0 ≤ N) (hr : r ≤ 0) : physicalSpline row n D N r = (row[0]! : ℝ)/D := by
  exact rowSpline_left row n D (mul_nonpos_of_nonneg_of_nonpos hN hr)

theorem physicalSpline_zero_tail (row : Array Nat) (n : ℕ) (D : ℝ) {N r : ℝ}
    (hN : 0 < N) (hzero : row[n]! = 0) (hr : (n:ℝ)/N ≤ r) :
    physicalSpline row n D N r = 0 := by
  apply rowSpline_zero_tail row n D hzero
  have hh := (div_le_iff₀ hN).1 hr
  nlinarith

theorem physicalMinimum_correct (row : Array Nat) (n : ℕ) (D : ℝ)
    {N l r u : ℝ} (hN : 0 ≤ N) (hl0 : 0 ≤ l) (hlr : l ≤ r) (hru : r ≤ u) :
    sampleMinimum row n D (N*l) (N*u) ≤ physicalSpline row n D N r := by
  exact sampleMinimum_correct row n D (mul_nonneg hN hl0)
    (mul_le_mul_of_nonneg_left hlr hN) (mul_le_mul_of_nonneg_left hru hN)

/-- Concrete numerator of the rational-coordinate evaluator. -/
def rationalNumerator (row : Array Nat) (n : ℕ) (X S : ℤ) : ℤ :=
  (row[min n (X/S).toNat]! : ℤ)*(S-X%S) +
    (row[min n (X/S+1).toNat]! : ℤ)*(X%S)

/-- A completely integer lower evaluator, with output scale B. -/
def lowerEval (row : Array Nat) (n : ℕ) (D B X S : ℤ) : ℤ :=
  (rationalNumerator row n X S * B)/(D*S)

theorem lowerEval_nonneg (row : Array Nat) (n : ℕ) (D B X S : ℤ)
    (hD : 0 < D) (hB : 0 < B) (hS : 0 < S) : 0 ≤ lowerEval row n D B X S := by
  have hr : 0 ≤ X%S := Int.emod_nonneg X (ne_of_gt hS)
  have hrs : X%S < S := Int.emod_lt_of_pos X hS
  have hcomp : 0 ≤ S-X%S := by omega
  have hn : 0 ≤ rationalNumerator row n X S :=
    add_nonneg (mul_nonneg (Nat.cast_nonneg _) hcomp) (mul_nonneg (Nat.cast_nonneg _) hr)
  exact Int.ediv_nonneg (mul_nonneg hn hB.le) (mul_nonneg hD.le hS.le)

theorem lowerEval_correct (row : Array Nat) (n : ℕ) (D B X S : ℤ)
    (hD : 0 < D) (hB : 0 < B) (hS : 0 < S) :
    ((lowerEval row n D B X S : ℤ):ℝ)/(B:ℝ) ≤
      rowSpline row n (D:ℝ) ((X:ℝ)/(S:ℝ)) := by
  have hh := Polya.MultishiftInterval.scaled_integer_floor_lower
    (rationalNumerator row n X S) (D*S) B (mul_pos hD hS) hB
  have hd : (D:ℝ) ≠ 0 := by exact_mod_cast (ne_of_gt hD)
  rw [rowSpline_rational_numerator row n (D:ℝ) X S hS hd]
  simpa [lowerEval, rationalNumerator] using hh

/-- Integer sample set: two lower endpoint evaluations and every contained
stored knot. All filtering, interpolation and minimum operations are integer
operations; unlike `samples`, this is a computational certificate component. -/
def integerSamples (row : Array Nat) (n : ℕ) (D B L U S : ℤ) : Finset ℤ :=
  insert (lowerEval row n D B L S) (insert (lowerEval row n D B U S)
    (((Finset.range (n+1)).filter (fun k : ℕ => L ≤ (k:ℤ)*S ∧ (k:ℤ)*S ≤ U)).image
      (fun k : ℕ => (row[k]! : ℤ)*B/D)))

theorem integerSamples_nonempty (row : Array Nat) (n : ℕ) (D B L U S : ℤ) :
    (integerSamples row n D B L U S).Nonempty := Finset.insert_nonempty _ _

def integerMinimum (row : Array Nat) (n : ℕ) (D B L U S : ℤ) : ℤ :=
  (integerSamples row n D B L U S).min' (integerSamples_nonempty row n D B L U S)

theorem integerMinimum_nonneg (row : Array Nat) (n : ℕ) (D B L U S : ℤ)
    (hD : 0 < D) (hB : 0 < B) (hS : 0 < S) : 0 ≤ integerMinimum row n D B L U S := by
  apply Finset.le_min'
  intro z hz
  simp only [integerSamples, Finset.mem_insert] at hz
  rcases hz with rfl | rfl | hz
  · exact lowerEval_nonneg row n D B L S hD hB hS
  · exact lowerEval_nonneg row n D B U S hD hB hS
  · obtain ⟨k, _, rfl⟩ := Finset.mem_image.mp hz
    exact Int.ediv_nonneg (mul_nonneg (Nat.cast_nonneg _) hB.le) hD.le

/-- Soundness of the complete integer endpoint/interior-knot minimum.
The conclusion is a real bound at every point of the entire interval. -/
theorem integerMinimum_correct (row : Array Nat) (n : ℕ) (D B L U S : ℤ)
    (hD : 0 < D) (hB : 0 < B) (hS : 0 < S) (hL : 0 ≤ L) {x : ℝ}
    (hlx : (L:ℝ)/(S:ℝ) ≤ x) (hxu : x ≤ (U:ℝ)/(S:ℝ)) :
    ((integerMinimum row n D B L U S : ℤ):ℝ)/(B:ℝ) ≤ rowSpline row n (D:ℝ) x := by
  have hBr : (0:ℝ) < (B:ℝ) := by exact_mod_cast hB
  have hSr : (0:ℝ) < (S:ℝ) := by exact_mod_cast hS
  have hLr : (0:ℝ) ≤ (L:ℝ) := by exact_mod_cast hL
  apply rowSpline_lower row n (D:ℝ) (div_nonneg hLr hSr.le) hlx hxu
  · have hh : integerMinimum row n D B L U S ≤ lowerEval row n D B L S := by
      apply Finset.min'_le
      simp [integerSamples]
    have hh' : ((integerMinimum row n D B L U S : ℤ):ℝ) ≤
        ((lowerEval row n D B L S : ℤ):ℝ) := by exact_mod_cast hh
    exact (div_le_div_of_nonneg_right hh' hBr.le).trans (lowerEval_correct row n D B L S hD hB hS)
  · have hh : integerMinimum row n D B L U S ≤ lowerEval row n D B U S := by
      apply Finset.min'_le
      simp [integerSamples]
    have hh' : ((integerMinimum row n D B L U S : ℤ):ℝ) ≤
        ((lowerEval row n D B U S : ℤ):ℝ) := by exact_mod_cast hh
    exact (div_le_div_of_nonneg_right hh' hBr.le).trans (lowerEval_correct row n D B U S hD hB hS)
  · intro k hkn hkl hku
    have hkL : L ≤ (k:ℤ)*S := by exact_mod_cast ((div_le_iff₀ hSr).1 hkl)
    have hkU : (k:ℤ)*S ≤ U := by exact_mod_cast ((le_div_iff₀ hSr).1 hku)
    have hh : integerMinimum row n D B L U S ≤ (row[k]! : ℤ)*B/D := by
      apply Finset.min'_le
      apply Finset.mem_insert_of_mem
      apply Finset.mem_insert_of_mem
      apply Finset.mem_image_of_mem
      exact Finset.mem_filter.mpr ⟨Finset.mem_range.mpr (by omega), ⟨hkL, hkU⟩⟩
    have hh' : ((integerMinimum row n D B L U S : ℤ):ℝ) ≤
        (((row[k]! : ℤ)*B/D : ℤ):ℝ) := by exact_mod_cast hh
    have hf := Polya.MultishiftInterval.scaled_integer_floor_lower (row[k]! : ℤ) D B hD hB
    exact (div_le_div_of_nonneg_right hh' hBr.le).trans (by simpa using hf)

/-- Physical knot spacing 1/N, directly consuming integer interval endpoints
L/S and U/S. This is the form needed for the certificate's grid N=40. -/
theorem integerPhysicalMinimum_correct (row : Array Nat) (n N : ℕ)
    (D B L U S : ℤ) (hD : 0 < D) (hB : 0 < B) (hS : 0 < S) (hL : 0 ≤ L)
    {r : ℝ} (hlr : (L:ℝ)/(S:ℝ) ≤ r) (hru : r ≤ (U:ℝ)/(S:ℝ)) :
    ((integerMinimum row n D B ((N:ℤ)*L) ((N:ℤ)*U) S : ℤ):ℝ)/(B:ℝ) ≤
      physicalSpline row n (D:ℝ) (N:ℝ) r := by
  apply integerMinimum_correct row n D B ((N:ℤ)*L) ((N:ℤ)*U) S hD hB hS
    (mul_nonneg (Nat.cast_nonneg N) hL)
  · push_cast
    calc
      (N:ℝ)*(L:ℝ)/(S:ℝ) = (N:ℝ)*((L:ℝ)/(S:ℝ)) := by ring
      _ ≤ (N:ℝ)*r := mul_le_mul_of_nonneg_left hlr (Nat.cast_nonneg N)
  · push_cast
    calc
      (N:ℝ)*r ≤ (N:ℝ)*((U:ℝ)/(S:ℝ)) := mul_le_mul_of_nonneg_left hru (Nat.cast_nonneg N)
      _ = (N:ℝ)*(U:ℝ)/(S:ℝ) := by ring

end Polya.MultishiftSpline
