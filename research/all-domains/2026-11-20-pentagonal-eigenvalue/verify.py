"""Exact rational comparisons in the pentagonal third-eigenvalue estimate."""

from fractions import Fraction as F
from pathlib import Path
import runpy
import sys

sys.dont_write_bytecode = True


def check(condition, message):
    if not condition:
        raise ArithmeticError(message)


def main():
    prior = Path(__file__).resolve().parents[1] / "2026-11-19-six-sector-eigenvalue" / "verify.py"
    disk = runpy.run_path(str(prior))
    disk["main"]()
    exp_bounds = disk["exp_bounds"]
    bessel_sign = disk["bessel_sign"]
    pi_lower = F("3.14159")
    pi_upper = F("3.14160")
    atan_upper = sum(F((-1) ** j, (2*j + 1) * 5**(2*j + 1))
                     for j in range(7))
    check(16*atan_upper - 4*(F(1, 239)-F(1, 3*239**3)) < pi_upper,
          "Machin upper bound")
    lower_root = F("2.40482")
    upper_root = F("2.40483")
    check(bessel_sign(0, lower_root) == 1 and bessel_sign(0, upper_root) == -1,
          "refined first-root bracket")
    c_lower = pi_lower * lower_root**2
    c_upper = pi_upper * upper_root**2

    b = F("37.25")
    h = F("22.725")
    check((25*b - 40*c_lower)/9 < h, "pentagonal cap on x1")
    S, T = h + 2*b, h*h + 2*b*b
    bound = F("96.90")
    spare = bound - F(7, 12)*S
    check(spare > 0 and spare**2 > F(3, 8)*(F(3, 2)*S*S - 3*T),
          "fourth-fifth Yang ellipse")
    for z, extras in [(136, 2), (165, 3)]:
        coef = 3 - F(extras, 3)
        check(coef*z*z - 4*S*z + 3*T > 0 and 2*coef*z > 4*S,
              "sixth or seventh Yang cap")
    pair = F("0.01486")
    check(F(27, 4)*exp_bounds(3*bound/20)[0] > pair**3,
          "fourth-fifth heat terms")
    heat = pair + sum(exp_bounds(x/20)[0] for x in (h, b, b, F(136), F(165)))
    check(heat > F("0.64782"), "lower heat sum")
    check((300*pi_upper - 40*c_lower)/9 < F("23.972"), "rank-three window")

    raised = F("37.625")
    x1 = F("23.75")
    check(25*raised-9*x1 > 40*c_upper and 25*F("37.5")-9*x1 < 40*c_lower,
          "pentagonal obstruction update")
    check(raised < 12*pi_lower and raised > 2*c_upper and x1 > c_upper,
          "strict countertest and individual lower bounds")
    print("PASS: third eigenvalue exceeds 37.25; heat lower sum exceeds 0.64782.")
    print("A rank-three violation requires x1 < 23.972.")
    print("The raised abstract double level 37.625 passes the pentagonal inequality.")


if __name__ == "__main__":
    main()
