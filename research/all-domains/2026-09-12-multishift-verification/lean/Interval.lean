import Mathlib.Analysis.SpecialFunctions.Sqrt
import Mathlib.Tactic

/-!
# Sound real interval bounds for the multi-shift scalar inequality

This module proves the real-analysis part of the product enclosure, including
the actual square-root kernel, the signed multiplier rule, and the infinite
tail. It also proves recursive rectangular coverage. It does not implement or
run the integer spline checker or replay the million-leaf numerical witness.
The spline interval minima in `kernel_product_enclosure` remain explicit
hypotheses to be supplied by such a checker, not asserted facts about the data.
-/

noncomputable section
open Set
open scoped BigOperators

namespace Polya.MultishiftInterval

/-- Integer Euclidean division by a positive denominator rounds toward minus
infinity, even for a negative numerator. -/
theorem integer_division_lower (a b : ℤ) (hb : 0 < b) :
    ((a / b : ℤ) : ℝ) ≤ (a : ℝ) / (b : ℝ) := by
  have hi := Int.ediv_mul_le a (ne_of_gt hb)
  have hr : ((a / b : ℤ) : ℝ) * (b : ℝ) ≤ (a : ℝ) := by exact_mod_cast hi
  exact (le_div_iff₀ (show (0:ℝ) < (b:ℝ) by exact_mod_cast hb)).2 hr

theorem integer_division_upper (a b : ℤ) (hb : 0 < b) :
    (a : ℝ) / (b : ℝ) ≤ - (((-a) / b : ℤ) : ℝ) := by
  have hh := integer_division_lower (-a) b hb
  push_cast at hh
  rw [neg_div] at hh
  linarith

theorem scaled_integer_floor_lower (a b B : ℤ) (hb : 0 < b) (hB : 0 < B) :
    (((a*B / b : ℤ) : ℝ) / (B:ℝ)) ≤ (a:ℝ)/(b:ℝ) := by
  have hh := integer_division_lower (a*B) b hb
  push_cast at hh
  have hBr : (0:ℝ) < (B:ℝ) := by exact_mod_cast hB
  apply (div_le_iff₀ hBr).2
  calc
    ((a*B / b : ℤ) : ℝ) ≤ (a:ℝ)*(B:ℝ)/(b:ℝ) := hh
    _ = (a:ℝ)/(b:ℝ)*(B:ℝ) := by ring

theorem integer_acceptance_sound (bound S : ℤ) (hS : 0 < S) {R : ℝ}
    (henclose : (bound:ℝ)/(S:ℝ) ≤ R) (haccept : 0 ≤ 500*bound+S) :
    -(1:ℝ)/500 ≤ R := by
  have hSr : (0:ℝ) < (S:ℝ) := by exact_mod_cast hS
  have hh : (0:ℝ) ≤ 500*(bound:ℝ)+(S:ℝ) := by exact_mod_cast haccept
  apply le_trans _ henclose
  apply (le_div_iff₀ hSr).2
  linarith

/-- Integer squared inequalities justify outward square-root bounds after
conversion to real numbers; no evaluation of real square roots is trusted. -/
theorem integer_sqrt_enclosure (lo hi n : ℤ)
    (hlo : 0 ≤ lo) (hhi : 0 ≤ hi) (hln : lo ^ 2 ≤ n) (hnh : n ≤ hi ^ 2) :
    (lo : ℝ) ≤ Real.sqrt (n : ℝ) ∧ Real.sqrt (n : ℝ) ≤ (hi : ℝ) := by
  have hl : (0:ℝ) ≤ (lo:ℝ) := by exact_mod_cast hlo
  have hh : (0:ℝ) ≤ (hi:ℝ) := by exact_mod_cast hhi
  have hln' : (lo:ℝ)^2 ≤ (n:ℝ) := by exact_mod_cast hln
  have hnh' : (n:ℝ) ≤ (hi:ℝ)^2 := by exact_mod_cast hnh
  constructor
  · exact (Real.le_sqrt hl ((sq_nonneg _).trans hln')).2 hln'
  · exact (Real.sqrt_le_left hh).2 hnh'

theorem scaled_integer_sqrt_enclosure (lo hi n : ℤ) {S : ℝ} (hS : 0 < S)
    (hlo : 0 ≤ lo) (hhi : 0 ≤ hi) (hln : lo ^ 2 ≤ n) (hnh : n ≤ hi ^ 2) :
    (lo:ℝ)/S ≤ Real.sqrt ((n:ℝ)/S^2) ∧
      Real.sqrt ((n:ℝ)/S^2) ≤ (hi:ℝ)/S := by
  rw [Real.sqrt_div' _ (sq_nonneg S), Real.sqrt_sq hS.le]
  have hh := integer_sqrt_enclosure lo hi n hlo hhi hln hnh
  exact ⟨div_le_div_of_nonneg_right hh.1 hS.le, div_le_div_of_nonneg_right hh.2 hS.le⟩

theorem affine_interval_extrema {a b l x u : ℝ} (hl : l ≤ x) (hu : x ≤ u) :
    min (a*l+b) (a*u+b) ≤ a*x+b ∧ a*x+b ≤ max (a*l+b) (a*u+b) := by
  by_cases ha : 0 ≤ a
  · constructor
    · exact (min_le_left _ _).trans (by nlinarith)
    · exact (show a*x+b ≤ a*u+b by nlinarith).trans (le_max_right _ _)
  · constructor
    · exact (min_le_right _ _).trans (by nlinarith)
    · exact (show a*x+b ≤ a*l+b by nlinarith).trans (le_max_left _ _)

/-- The independent checker's unrounded affine-spline numerator is exactly
the corresponding interpolation, at arbitrary nonzero scales. -/
theorem spline_numerator_identity (a b r D S : ℝ) (hD : D ≠ 0) (hS : S ≠ 0) :
    (a*S + (b-a)*r)/(D*S) = (1-r/S)*(a/D)+(r/S)*(b/D) := by
  field_simp
  ring

def h (W : ℝ → ℝ) (τ r : ℝ) : ℝ := r * (r ^ 2 + τ) * W r

def kernel (W : ℝ → ℝ) (τ q s : ℝ) : ℝ :=
  (h W τ (q + Real.sqrt (s ^ 2 + τ)) + h W τ |q - Real.sqrt (s ^ 2 + τ)|) /
    (2 * q * (s ^ 2 + τ))

/-- The sign is decided using the lower difference, including a lower bound
that crosses zero while the actual difference is positive. -/
theorem signed_multiplier_lower {d x μ μlo μhi : ℝ}
    (hdx : d ≤ x) (hμ : 0 ≤ μ) (hlo : μlo ≤ μ) (hhi : μ ≤ μhi) :
    (if 0 ≤ d then μlo * d else μhi * d) ≤ μ * x := by
  split_ifs with hd
  · exact (mul_le_mul_of_nonneg_right hlo hd).trans
      (mul_le_mul_of_nonneg_left hdx hμ)
  · exact (mul_le_mul_of_nonpos_right hhi (le_of_lt (lt_of_not_ge hd))).trans
      (mul_le_mul_of_nonneg_left hdx hμ)

theorem quadratic_difference_lower {q q0 s s1 : ℝ}
    (hq0 : 0 ≤ q0) (hq : q0 ≤ q) (hs : 0 ≤ s) (hs1 : s ≤ s1) :
    q0 ^ 2 - s1 ^ 2 ≤ q ^ 2 - s ^ 2 := by
  have hq2 : q0 ^ 2 ≤ q ^ 2 := by nlinarith
  have hs2 : s ^ 2 ≤ s1 ^ 2 := by nlinarith
  linarith

theorem polynomial_mono {τ l r : ℝ} (hτ : 0 ≤ τ) (hl : 0 ≤ l) (hlr : l ≤ r) :
    l * (l ^ 2 + τ) ≤ r * (r ^ 2 + τ) := by
  have hr : 0 ≤ r := hl.trans hlr
  apply mul_le_mul hlr
  · nlinarith
  · positivity
  · exact hr

/-- Monotonicity of the polynomial factor and an interval spline minimum. -/
theorem h_product_lower {W : ℝ → ℝ} {τ l r w : ℝ}
    (hτ : 0 ≤ τ) (hl : 0 ≤ l) (hlr : l ≤ r) (hw : 0 ≤ w) (hwW : w ≤ W r) :
    l * (l ^ 2 + τ) * w ≤ h W τ r := by
  unfold h
  apply mul_le_mul (polynomial_mono hτ hl hlr) hwW hw
  have hr : 0 ≤ r := hl.trans hlr
  positivity

theorem h_nonneg {W : ℝ → ℝ} {τ r : ℝ}
    (hτ : 0 ≤ τ) (hr : 0 ≤ r) (hW : 0 ≤ W r) : 0 ≤ h W τ r := by
  unfold h
  positivity

/-- Only the point has q,s>0. The box's lower endpoints may be zero. -/
theorem denominator_pos {q s τ : ℝ} (hq : 0 < q) (hs : 0 < s) (hτ : 0 ≤ τ) :
    0 < 2 * q * (s ^ 2 + τ) := by
  have : 0 < s ^ 2 := sq_pos_of_pos hs
  positivity

theorem denominator_upper {q q1 s s1 τ : ℝ}
    (hq : 0 ≤ q) (hqq1 : q ≤ q1) (hs : 0 ≤ s) (hss1 : s ≤ s1) (hτ : 0 ≤ τ) :
    2 * q * (s ^ 2 + τ) ≤ 2 * q1 * (s1 ^ 2 + τ) := by
  apply mul_le_mul (by linarith : 2*q ≤ 2*q1)
  · nlinarith
  · positivity
  · linarith

theorem root_enclosure {s s0 s1 τ : ℝ}
    (hs0 : 0 ≤ s0) (hs : s0 ≤ s) (hs1 : s ≤ s1) :
    Real.sqrt (s0 ^ 2 + τ) ≤ Real.sqrt (s ^ 2 + τ) ∧
    Real.sqrt (s ^ 2 + τ) ≤ Real.sqrt (s1 ^ 2 + τ) := by
  constructor <;> apply Real.sqrt_le_sqrt <;> nlinarith

def absLower (l u : ℝ) : ℝ := max 0 (max l (-u))
def absUpper (l u : ℝ) : ℝ := max |l| |u|

theorem abs_image {l x u : ℝ} (hl : l ≤ x) (hu : x ≤ u) :
    absLower l u ≤ |x| ∧ |x| ≤ absUpper l u := by
  constructor
  · unfold absLower
    apply max_le (abs_nonneg x)
    apply max_le
    · exact hl.trans (le_abs_self x)
    · exact (neg_le_neg hu).trans (neg_le_abs x)
  · exact abs_le_max_abs_abs hl hu

/-- The product enclosure accepts arbitrary outward root bounds, including
rounded integer roots. Bounds for the whole box may be substituted here at
each point. Only q,s themselves must be positive. -/
theorem kernel_product_enclosure_roots
    {W : ℝ → ℝ} {τ q s q0 q1 s1 a0 a1 wp wm : ℝ}
    (hτ : 0 ≤ τ) (hq : 0 < q) (hs : 0 < s)
    (hq0 : 0 ≤ q0) (hqlo : q0 ≤ q) (hqhi : q ≤ q1) (hshi : s ≤ s1)
    (ha0 : 0 ≤ a0) (halo : a0 ≤ Real.sqrt (s ^ 2 + τ))
    (hahi : Real.sqrt (s ^ 2 + τ) ≤ a1)
    (hwp : 0 ≤ wp) (hwm : 0 ≤ wm)
    (hplus : ∀ r ∈ Icc (q0+a0) (q1+a1), wp ≤ W r)
    (hminus : ∀ r ∈ Icc (absLower (q0-a1) (q1-a0))
        (absUpper (q0-a1) (q1-a0)), wm ≤ W r) :
    ((q0+a0)*((q0+a0)^2+τ)*wp +
      absLower (q0-a1) (q1-a0) * ((absLower (q0-a1) (q1-a0))^2+τ)*wm) /
      (2*q1*(s1^2+τ)) ≤ kernel W τ q s := by
  have hp : q0+a0 ≤ q+Real.sqrt (s^2+τ) ∧ q+Real.sqrt (s^2+τ) ≤ q1+a1 := by
    constructor <;> linarith
  have hm := abs_image
    (show q0-a1 ≤ q-Real.sqrt (s^2+τ) by linarith)
    (show q-Real.sqrt (s^2+τ) ≤ q1-a0 by linarith)
  have hlp : 0 ≤ q0+a0 := add_nonneg hq0 ha0
  have hlm : 0 ≤ absLower (q0-a1) (q1-a0) := le_max_left _ _
  have hpbound := h_product_lower hτ hlp hp.1 hwp (hplus _ hp)
  have hmbound := h_product_lower hτ hlm hm.1 hwm (hminus _ hm)
  have hn := add_le_add hpbound hmbound
  have hnum : 0 ≤ (q0+a0)*((q0+a0)^2+τ)*wp +
      absLower (q0-a1) (q1-a0) * ((absLower (q0-a1) (q1-a0))^2+τ)*wm := by
    positivity
  have hd := denominator_pos hq hs hτ
  have hdu := denominator_upper hq.le hqhi hs.le hshi hτ
  unfold kernel
  exact (div_le_div_of_nonneg_left hnum hd hdu).trans
    (div_le_div_of_nonneg_right hn hd.le)

/-- Exact product bound for the actual shifted kernel. The two interval
minimum hypotheses are the explicit remaining spline-checker obligations. -/
theorem kernel_product_enclosure
    {W : ℝ → ℝ} {τ q s q0 q1 s0 s1 wp wm : ℝ}
    (hτ : 0 ≤ τ) (hq : 0 < q) (hs : 0 < s)
    (hq0 : 0 ≤ q0) (hqlo : q0 ≤ q) (hqhi : q ≤ q1)
    (hs0 : 0 ≤ s0) (hslo : s0 ≤ s) (hshi : s ≤ s1)
    (hwp : 0 ≤ wp) (hwm : 0 ≤ wm)
    (hplus : ∀ r ∈ Icc (q0 + Real.sqrt (s0 ^ 2 + τ))
        (q1 + Real.sqrt (s1 ^ 2 + τ)), wp ≤ W r)
    (hminus : ∀ r ∈ Icc
        (absLower (q0 - Real.sqrt (s1 ^ 2 + τ)) (q1 - Real.sqrt (s0 ^ 2 + τ)))
        (absUpper (q0 - Real.sqrt (s1 ^ 2 + τ)) (q1 - Real.sqrt (s0 ^ 2 + τ))),
        wm ≤ W r) :
    let lp := q0 + Real.sqrt (s0 ^ 2 + τ)
    let lm := absLower (q0 - Real.sqrt (s1 ^ 2 + τ))
      (q1 - Real.sqrt (s0 ^ 2 + τ))
    (lp * (lp ^ 2 + τ) * wp + lm * (lm ^ 2 + τ) * wm) /
      (2 * q1 * (s1 ^ 2 + τ)) ≤ kernel W τ q s := by
  dsimp only
  obtain ⟨hal, hau⟩ := root_enclosure (τ := τ) hs0 hslo hshi
  exact kernel_product_enclosure_roots hτ hq hs hq0 hqlo hqhi hshi
    (Real.sqrt_nonneg _) hal hau hwp hwm hplus hminus

theorem kernel_nonneg {W : ℝ → ℝ} {τ q s : ℝ}
    (hτ : 0 ≤ τ) (hq : 0 < q) (hs : 0 < s)
    (hW : ∀ r, 0 ≤ r → 0 ≤ W r) : 0 ≤ kernel W τ q s := by
  unfold kernel
  have hp : 0 ≤ q + Real.sqrt (s ^ 2 + τ) := by positivity
  have hm := abs_nonneg (q - Real.sqrt (s ^ 2 + τ))
  exact div_nonneg (add_nonneg (h_nonneg hτ hp (hW _ hp))
    (h_nonneg hτ hm (hW _ hm))) (denominator_pos hq hs hτ).le

def residual {ι : Type*} (shifts : Finset ι) (τ : ι → ℝ) (W : ι → ℝ → ℝ)
    (V μ : ℝ → ℝ) (q s : ℝ) : ℝ :=
  V q + ∑ i ∈ shifts, kernel (W i) (τ i) q s + μ s * (q ^ 2 - s ^ 2) - 1

/-- Assembly of the local real enclosures. In application the individual
kernel inequalities come from `kernel_product_enclosure`, not a residual
inequality supplied as a hypothesis. -/
theorem residual_enclosure {ι : Type*} (shifts : Finset ι) (τ : ι → ℝ)
    (W : ι → ℝ → ℝ) (V μ : ℝ → ℝ) (L : ι → ℝ)
    {q s q0 s1 v μlo μhi : ℝ}
    (hq0 : 0 ≤ q0) (hq : q0 ≤ q) (hs : 0 ≤ s) (hs1 : s ≤ s1)
    (hv : v ≤ V q) (hμ : 0 ≤ μ s) (hμlo : μlo ≤ μ s) (hμhi : μ s ≤ μhi)
    (hK : ∀ i ∈ shifts, L i ≤ kernel (W i) (τ i) q s) :
    v + ∑ i ∈ shifts, L i +
      (if 0 ≤ q0^2-s1^2 then μlo*(q0^2-s1^2) else μhi*(q0^2-s1^2)) - 1
      ≤ residual shifts τ W V μ q s := by
  have hsum := Finset.sum_le_sum hK
  have hm := signed_multiplier_lower (quadratic_difference_lower hq0 hq hs hs1)
    hμ hμlo hμhi
  unfold residual
  linarith

/-- This proves the unbounded q-tail of the actual residual. -/
theorem residual_tail {ι : Type*} (shifts : Finset ι) (τ : ι → ℝ)
    (W : ι → ℝ → ℝ) (V μ : ℝ → ℝ) {q s : ℝ}
    (hq : 2 ≤ q) (hs : 0 < s) (hs1 : s ≤ 1)
    (hτ : ∀ i ∈ shifts, 0 ≤ τ i)
    (hW : ∀ i ∈ shifts, ∀ r, 0 ≤ r → 0 ≤ W i r)
    (hV : 0 ≤ V q) (hμ : (1:ℝ)/3 ≤ μ s) :
    0 ≤ residual shifts τ W V μ q s := by
  have hqpos : 0 < q := by linarith
  have hsum : 0 ≤ ∑ i ∈ shifts, kernel (W i) (τ i) q s := by
    exact Finset.sum_nonneg fun i hi => kernel_nonneg (hτ i hi) hqpos hs (hW i hi)
  have hd : 3 ≤ q ^ 2 - s ^ 2 := by nlinarith
  have hm := mul_le_mul_of_nonneg_right hμ (show 0 ≤ q ^ 2 - s ^ 2 by linarith)
  unfold residual
  nlinarith

/-- A finite subdivision proof tree with explicit leaf propositions. This
generic object proves coverage only, not correctness of an unimplemented
integer leaf checker. -/
inductive RectangleCertificate (P : ℝ → ℝ → Prop) : ℝ → ℝ → ℝ → ℝ → Prop
  | leaf {q0 q1 s0 s1 : ℝ}
      (h : ∀ q ∈ Icc q0 q1, ∀ s ∈ Icc s0 s1, P q s) :
      RectangleCertificate P q0 q1 s0 s1
  | splitQ {q0 q1 s0 s1 mid : ℝ}
      (left : RectangleCertificate P q0 mid s0 s1)
      (right : RectangleCertificate P mid q1 s0 s1) :
      RectangleCertificate P q0 q1 s0 s1
  | splitS {q0 q1 s0 s1 mid : ℝ}
      (left : RectangleCertificate P q0 q1 s0 mid)
      (right : RectangleCertificate P q0 q1 mid s1) :
      RectangleCertificate P q0 q1 s0 s1

theorem RectangleCertificate.sound {P : ℝ → ℝ → Prop} {q0 q1 s0 s1 : ℝ}
    (certificate : RectangleCertificate P q0 q1 s0 s1) :
    ∀ q ∈ Icc q0 q1, ∀ s ∈ Icc s0 s1, P q s := by
  induction certificate with
  | leaf h => exact h
  | @splitQ q0 q1 s0 s1 mid left right ihl ihr =>
      intro q hq s hs
      rcases le_total q mid with h | h
      · exact ihl q ⟨hq.1, h⟩ s hs
      · exact ihr q ⟨h, hq.2⟩ s hs
  | @splitS q0 q1 s0 s1 mid left right ihl ihr =>
      intro q hq s hs
      rcases le_total s mid with h | h
      · exact ihl q hq s ⟨hs.1, h⟩
      · exact ihr q hq s ⟨h, hs.2⟩

end Polya.MultishiftInterval
