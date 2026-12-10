import Mathlib.Analysis.SpecialFunctions.Integrals.Basic
import Mathlib.Tactic

/-!
# Exact integration of affine witness segments

This is an integral identity for the actual affine interpolant, including the
radial weight and both Jacobian factors. Its finite weighted sum is evaluated
on the full stored data in `Witness.lean`.
-/

namespace Polya.MultishiftSplineCost

open MeasureTheory

theorem affine_radial_segment (i a b : ℝ) :
    (∫ x in (0:ℝ)..1, 2 * (i+x) * ((1-x)*a+x*b)) =
      ((3*i+1)*a + (3*i+2)*b) / 3 := by
  have heq : (fun x : ℝ => 2 * (i+x) * ((1-x)*a+x*b)) =
      (fun x => 2*i*a + (2*(i*(b-a)+a))*x + (2*(b-a))*x^2) := by
    funext x
    ring
  rw [heq]
  have h0 : IntervalIntegrable (fun _ : ℝ => 2*i*a) volume 0 1 :=
    intervalIntegrable_const
  have h1 : IntervalIntegrable (fun x : ℝ => (2*(i*(b-a)+a))*x) volume 0 1 :=
    (continuous_const.mul continuous_id).intervalIntegrable _ _
  have h2 : IntervalIntegrable (fun x : ℝ => (2*(b-a))*x^2) volume 0 1 :=
    (continuous_const.mul (continuous_id.pow 2)).intervalIntegrable _ _
  rw [intervalIntegral.integral_add (h0.add h1) h2,
    intervalIntegral.integral_add h0 h1,
    intervalIntegral.integral_const, intervalIntegral.integral_const_mul,
    intervalIntegral.integral_const_mul, integral_id, integral_pow]
  norm_num
  ring

/-- Under r=(i+x)/n, dr=dx/n, the radial factor contributes the second n.
The formula is exactly the source's denominator 3*40^2*2^30 at n=40. -/
theorem affine_radial_segment_scaled (i a b n D : ℝ) :
    (∫ x in (0:ℝ)..1,
      2 * ((i+x)/n) * (((1-x)*a+x*b)/D) / n) =
      ((3*i+1)*a + (3*i+2)*b) / (3*n^2*D) := by
  have heq : (fun x : ℝ => 2 * ((i+x)/n) * (((1-x)*a+x*b)/D) / n) =
      (fun x => (1/(n^2*D)) * (2*(i+x)*((1-x)*a+x*b))) := by
    funext x
    ring
  rw [heq, intervalIntegral.integral_const_mul, affine_radial_segment]
  ring

end Polya.MultishiftSplineCost
