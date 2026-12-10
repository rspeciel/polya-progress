"""Exact checks for the abstract six-sector spectral obstruction.

Run with python3 verify.py. This uses the Bessel sign test in the companion
six-sector eigenvalue certificate and otherwise only the standard library.
"""

import runpy
import sys
from fractions import Fraction as F
from pathlib import Path

sys.dont_write_bytecode = True
companion = Path(__file__).resolve().parents[1] / "2026-11-19-six-sector-eigenvalue/verify.py"
helpers = runpy.run_path(str(companion))
check = helpers["check"]
bessel_sign = helpers["bessel_sign"]


def disk_brackets():
    pi_lo, pi_hi = F("3.14159"), F("3.14160")
    terms = [F((-1)**j, (2*j+1) * 5**(2*j+1)) for j in range(6)]
    b = F(1, 239)
    check(16*sum(terms) - 4*b > pi_lo, "lower Machin bound")
    check(16*sum(terms[:5]) - 4*(b-b**3/3) < pi_hi, "upper Machin bound")
    roots = [(0, "2.40482"), (1, "3.83170"), (2, "5.13562"),
             (0, "5.52007"), (3, "6.38015"), (1, "7.01558"),
             (4, "7.58834"), (2, "8.41724"), (0, "8.65372"),
             (5, "8.77148")]
    roots = [(m, F(s)) for m, s in roots]
    width = F(1, 1000)
    for m in range(7):
        wanted = [(r, r+width) for order, r in roots if order == m]
        points = set(map(F, range(1, 10)))
        for lo, hi in wanted:
            points.update((lo, hi))
        grid = sorted(points)
        signs = [bessel_sign(m, r) for r in grid]
        changes = [(a, b) for a, b, sa, sb
                   in zip(grid, grid[1:], signs, signs[1:]) if sa != sb]
        check(signs[0] == 1 and changes == wanted, f"Bessel brackets m={m}")
    spectrum = []
    for m, r in roots:
        bracket = (pi_lo*r*r, pi_hi*(r+width)**2)
        spectrum.extend([bracket] * (1 if m == 0 else 2))
    check(all(a[1] < b[0] for a, b in zip(spectrum, spectrum[1:]) if a != b),
          "disk eigenvalue ordering")
    return spectrum


def yang_checks(ref, prefix):
    S_lower = sum(prefix) - sum(hi for lo, hi in ref[:3]) + 7*11
    T_upper = sum(x*x-lo*lo for x, (lo, hi) in zip(prefix, ref[:3]))
    T_upper += sum(22*hi+121 for lo, hi in ref[3:10])
    check(S_lower > 65 and T_upper < 17900, "finite-edit Yang corrections")
    check(ref[14][0] > 225 and -4*210*65 + 3*17900 < 0, "large threshold sign")
    spec = [(v, v) for v in prefix] + [(lo+11, hi+11) for lo, hi in ref[3:10]]
    spec.extend(ref[10:14])
    upper_bounds = []
    for k in range(1, len(spec)):
        lo, hi = spec[k]
        upper = F(0)
        for a, b in spec[:k]:
            upper += max(u*v for u in (lo-b, hi-a) for v in (lo-3*b, hi-3*a))
        upper_bounds.append(upper)
    check(max(upper_bounds) == F(-7425, 16), "finite Yang thresholds")


def heat_check(mu):
    # Four times the upper bounds used for the first ten disk eigenvalues.
    upper4 = [73, 185, 185, 332, 332, 384, 512, 512, 620, 620]
    check(all(4*hi < u for (_, hi), u in zip(mu, upper4)), "heat exponents")
    terms = {73: 1, 185: 2, 95: -1, 150: -2}
    for u in upper4[3:]:
        terms[u] = terms.get(u, 0) + 1
        terms[u+44] = terms.get(u+44, 0) - 1
    check(sum(terms.values()) == 0, "polynomial at one")
    coeffs = []
    running = 0
    for power in range(73, max(terms)):
        running += terms.get(power, 0)
        coeffs.append(running)

    # Outward lower Horner enclosure on [k/N,(k+1)/N], in units of 1/D.
    N, D = 4000, 2**50
    minima = []
    for k in range(N):
        lower = 0
        for a in reversed(coeffs):
            endpoint = k if lower >= 0 else k+1
            lower = a*D + lower*endpoint//N
        minima.append(lower)
    check(min(minima) == 94864713696795, "uniform polynomial lower bound")


def main():
    mu = disk_brackets()
    # Verify one explicit uniform neighborhood of the first 15 disk levels.
    epsilon = F(1, 1000)
    ref = [(lo-epsilon, hi+epsilon) for lo, hi in mu[:15]]
    prefix = [F(95, 4), F(75, 2), F(75, 2)]
    check(9*prefix[2]-5*prefix[0] > 12*ref[0][1], "six-sector inequality")
    check(prefix[2] < 12*F("3.14159") and prefix[2] < ref[3][0]+11,
          "strict rank-three failure and ordering")
    check(ref[9][1]+11 < ref[10][0], "ordering at the reference tail")
    yang_checks(ref, prefix)
    heat_check(ref)
    print("PASS: finite edit through index 10; reference radius 1/1000.")
    print("Six-sector inequality, all Yang thresholds and all heat times.")
    print("Finite Yang maximum upper bound -7425/16. "
          "Heat polynomial lower bound 94864713696795 / 2^50.")


if __name__ == "__main__":
    main()
