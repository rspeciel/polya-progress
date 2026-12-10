import Mathlib.Analysis.SpecialFunctions.Trigonometric.Basic
import Mathlib.Tactic.NormNum

/-!
# Exact stored data and constants for the multishift bound

The complete witness is embedded below. Closed finite checks use Lean's kernel
reduction, not an external checker or native_decide. The cost theorem proves the
weighted sum of the actual integers. The interpretation of this sum as spline
integration and the million-leaf continuous inequality are separate obligations.
-/

namespace Polya.MultishiftWitness

open scoped BigOperators

set_option maxRecDepth 8192
set_option maxHeartbeats 2000000

/-- Knot values have denominator 2^30; there are nine rows of 121 values. -/
def values : Array (Array Nat) := #[
  #[2147483648, 1044318457, 1131191063, 1175111668, 1168392825, 1145195348, 1117947023, 1084342563, 1042053862, 987613687, 934284439, 878650021, 822034829, 764430779, 701543341, 632832291, 562293904, 488876854, 415513692, 342363851, 271702406, 201370457, 143360648, 96773148, 55494874, 26222587, 4638188, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0],
  #[0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 2, 0, 2, 1, 1, 1, 1, 1, 1, 0, 0, 0, 213128, 355802, 470185, 525999, 726082, 825357, 995648, 1242220, 1228468, 607575, 539402, 169233, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 57355, 552861, 1441931, 0, 0, 0, 0, 0, 0, 0, 1112481, 13051648, 36520107, 71464253, 125104394, 227113280, 311994646, 371944573, 364052415, 350666909, 337150122, 323539261, 309821701, 296059795, 282253706, 268434950, 254616254, 240812334, 227034803, 213304616, 199617705, 186003288, 172446494, 158982133, 145586689, 132299323, 119089693, 106000298, 92995369, 80119906, 67334021, 54684532, 42128232, 29713183, 17394000, 5219547, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0],
  #[0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 588944, 650519, 417611, 0, 0, 0, 48044, 695150, 498712, 0, 0, 403351, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 50173, 378785, 0, 0, 0, 0, 486175, 0, 5009723, 13644583, 22786175, 38931876, 53123482, 68613933, 52821806, 27546097, 3704691, 0, 0, 7781, 0, 2409, 0, 1811, 0, 0, 2005, 0, 1605, 0, 1281, 0, 1003, 0, 789, 0, 584, 0, 464, 0, 276, 0, 279, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0],
  #[0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 253026, 788380, 422296, 0, 0, 406402, 860059, 1927533, 2816609, 2224313, 1042262, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 163836, 1550426, 1112886, 902654, 0, 0, 7730519, 25070040, 54526538, 86904745, 120982595, 143524677, 134993883, 85718968, 35967368, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0],
  #[0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 449467, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 852106, 1983126, 3479179, 4959010, 6520854, 6570970, 6114977, 3991491, 1045709, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 2537, 0, 0, 0, 0, 1550115, 8398505, 24766772, 44315377, 65371384, 79675019, 83059552, 76001656, 51279961, 22659671, 8080488, 0, 0, 0, 13946, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0],
  #[0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 424269, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 20744, 0, 877675, 2127451, 2996693, 1779281, 1010398, 377607, 0, 0, 0, 0, 0, 426796, 421437, 451303, 197667, 0, 0, 0, 0, 0, 0, 0, 0, 1999832, 6105836, 13733124, 31570631, 63293000, 98787049, 126401083, 141913615, 139506933, 123734324, 87775515, 52104988, 27081366, 5989093, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0],
  #[0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 215439, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 59415, 0, 9922, 0, 334387, 1295841, 630719, 0, 0, 0, 80690, 0, 0, 463887, 219520, 189217, 234667, 66410, 0, 0, 0, 783553, 3124792, 6642573, 12103911, 21014602, 32098860, 39321375, 36992836, 27219350, 16897928, 9226315, 4258957, 0, 670946, 421807, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0],
  #[0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 24135, 0, 0, 190878, 392498, 314011, 0, 0, 546398, 0, 0, 347901, 0, 0, 0, 183537, 467905, 183937, 0, 25756, 133009, 0, 0, 212199, 1970244, 5849661, 13794362, 23861654, 33822459, 45537006, 59305701, 68321429, 69022542, 64761512, 51357446, 37122954, 24279708, 8453871, 3361831, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0],
  #[0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 33123, 593156, 1180141, 1441398, 912739, 1000070, 615289, 0, 0, 0, 801545, 5307591, 11027712, 17375869, 24845199, 32782147, 41878484, 51872322, 62422586, 73769233, 85573137, 97470873, 109496001, 121603992, 133611095, 143775030, 151267816, 153086943, 148871655, 142015394, 127178796, 105549928, 85024926, 64110037, 44394856, 27611623, 13940605, 4818403, 626089, 0, 0, 0]
]

def multiplier : Array Nat := #[1073741824, 1073741824, 1073741824, 1073741824, 1073741824, 1073741824, 1073741824, 1073741824, 884687902, 710353470, 711965071, 708285187, 699418209, 677478873, 664861795, 646192742, 632575128, 615886679, 592367437, 574889820, 563080741, 552018590, 548023607, 546030258, 529760642, 523883177, 518874232, 521398091, 531727363, 526465447, 535150194, 532860937, 528422523, 518082043, 519702727, 555069553, 595524758, 642110115, 696375998, 760446189, 837245350]

def shifts16 : Array Nat := #[0, 4, 9, 16, 25, 36, 49, 64]

def dataChecks : Bool :=
  values.size == 9 &&
  values.all (fun row => row.size == 121 && row[120]! == 0 &&
    row.all (fun x => x <= 4 * 1073741824)) &&
  (values[0]!)[0]! == 2 * 1073741824 &&
  multiplier.size == 41 && multiplier.all (fun x => 1073741824 <= 3*x)

/-- Full dimensions, nonnegative natural data, zero endpoints, V(0), and mu floor. -/
theorem dataChecks_true : dataChecks = true := by decide +kernel

def weightedNumerator : Nat :=
  ∑ j ∈ Finset.range 9, ∑ i ∈ Finset.range 120,
    ((3*i+1)*(values[j]!)[i]! + (3*i+2)*(values[j]!)[i+1]!)

/-- This equation is checked by reducing all 1,089 stored knot values. -/
theorem weightedNumerator_eq : weightedNumerator = 6842732394584 := by decide +kernel

/-- Typed finite bounds, with the final endpoint included. -/
theorem multiplier_bounds : ∀ i : Fin 41,
    1073741824 ≤ 3 * multiplier[i.val]! ∧ multiplier[i.val]! ≤ 1073741824 := by
  decide +kernel

theorem spline_zero_endpoints : ∀ j : Fin 9, (values[j.val]!)[120]! = 0 := by
  decide +kernel

/-- The actual affine multiplier on an individual grid cell, in local
coordinate x. All forty cells and both endpoint values are included. -/
noncomputable def multiplierSegment (i : Fin 40) (x : ℝ) : ℝ :=
  (1-x) * ((multiplier[i.val]! : ℝ) / 1073741824) +
    x * ((multiplier[i.val+1]! : ℝ) / 1073741824)

theorem multiplierSegment_bounds (i : Fin 40) {x : ℝ}
    (hx : 0 ≤ x) (hx1 : x ≤ 1) :
    (1:ℝ)/3 ≤ multiplierSegment i x ∧ multiplierSegment i x ≤ 1 := by
  have hi0 : i.val < 41 := by omega
  have hi1 : i.val+1 < 41 := by omega
  have h0 := multiplier_bounds ⟨i.val, hi0⟩
  have h1 := multiplier_bounds ⟨i.val+1, hi1⟩
  have h0lo : (1073741824:ℝ) ≤ 3 * (multiplier[i.val]! : ℝ) := by
    exact_mod_cast h0.1
  have h1lo : (1073741824:ℝ) ≤ 3 * (multiplier[i.val+1]! : ℝ) := by
    exact_mod_cast h1.1
  have h0hi : (multiplier[i.val]! : ℝ) ≤ 1073741824 := by exact_mod_cast h0.2
  have h1hi : (multiplier[i.val+1]! : ℝ) ≤ 1073741824 := by exact_mod_cast h1.2
  have ha : (1:ℝ)/3 ≤ (multiplier[i.val]! : ℝ)/1073741824 := by linarith
  have hb : (1:ℝ)/3 ≤ (multiplier[i.val+1]! : ℝ)/1073741824 := by linarith
  have hc : (multiplier[i.val]! : ℝ)/1073741824 ≤ 1 := by linarith
  have hd : (multiplier[i.val+1]! : ℝ)/1073741824 ≤ 1 := by linarith
  have hcomp : 0 ≤ 1-x := sub_nonneg.mpr hx1
  constructor
  · unfold multiplierSegment
    have h := add_le_add (mul_le_mul_of_nonneg_left ha hcomp)
      (mul_le_mul_of_nonneg_left hb hx)
    linarith
  · unfold multiplierSegment
    have h := add_le_add (mul_le_mul_of_nonneg_left hc hcomp)
      (mul_le_mul_of_nonneg_left hd hx)
    linarith

noncomputable def rawCost : ℝ := 855341549323 / 644245094400
noncomputable def rho : ℝ := 499 / 500
noncomputable def countingCost : ℝ := 4276707746615 / 3214783021056
noncomputable def coefficient : ℝ := 12859132084224 / 4276707746615

/-- The affine-spline cost formula evaluated on the actual stored data. -/
theorem rawCost_from_knots :
    (weightedNumerator : ℝ) / (3 * 40^2 * (1073741824 : ℝ)) = rawCost := by
  rw [weightedNumerator_eq]
  norm_num [rawCost]

theorem rho_pos : 0 < rho := by norm_num [rho]
theorem rawCost_pos : 0 < rawCost := by norm_num [rawCost]
theorem countingCost_pos : 0 < countingCost := by norm_num [countingCost]

theorem cost_div_rho : rawCost / rho = countingCost := by
  norm_num [rawCost, rho, countingCost]

theorem countingCost_lt_four_thirds : countingCost < 4 / 3 := by
  norm_num [countingCost]

theorem coefficient_eq : 4 * rho / rawCost = coefficient := by
  norm_num [rho, rawCost, coefficient]

theorem coefficient_gt_three : 3 < coefficient := by
  norm_num [coefficient]

/-- Conversion at E=lambda_k. The hypothesis is the actual strict dual mass
bound, with Q=A E/(4 pi); no spectral assumptions are silently introduced. -/
theorem eigenvalue_bound_of_dual_mass (A E : ℝ) (k : ℕ)
    (hA : 0 < A) (hE : 0 < E)
    (hbudget : rho * (k : ℝ) / (A * E / (4 * Real.pi)) < rawCost) :
    coefficient * Real.pi * (k : ℝ) / A < E := by
  have hpi : 0 < Real.pi := Real.pi_pos
  have hQ : 0 < A * E / (4 * Real.pi) := by positivity
  have hc : 0 < rawCost := rawCost_pos
  have hb := (div_lt_iff₀ hQ).mp hbudget
  rw [div_lt_iff₀ hA]
  rw [← coefficient_eq]
  field_simp at hb ⊢
  nlinarith

end Polya.MultishiftWitness
