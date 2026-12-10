"""Exact rational checks for product moments and global modulation.

Run with python3 -B. No third-party packages. All assertions are rational;
decimal output is presentation only. Infinite identities and tail proofs
are given in product_bootstrap.tex, not inferred from these truncations.
"""
from fractions import Fraction as F
from math import comb
from pathlib import Path
import json


def atan_bounds(q, terms):
    s = sum((F((-1) ** j, (2*j+1) * q ** (2*j+1))
             for j in range(terms)), F(0))
    t = F((-1) ** terms, (2*terms+1) * q ** (2*terms+1))
    return min(s, s+t), max(s, s+t)


a, b = atan_bounds(5, 50)
c, d = atan_bounds(239, 15)
PI_LO, PI_HI = 16*a-4*d, 16*b-4*c
assert F(314159265358979323846, 10**20) < PI_LO < PI_HI
assert PI_HI < F(314159265358979323847, 10**20)


def interval_div_pi(q, power):
    return q / PI_HI**power, q / PI_LO**power


def show(interval):
    return {"lower": str(interval[0]), "upper": str(interval[1]),
            "decimal_for_display": [float(x) for x in interval]}


output = {"status": "all exact rational assertions passed",
          "pi_interval": show((PI_LO, PI_HI)),
          "cylinder_boost": [], "square_boost": [],
          "square_product_moments": []}

# Cylinder ground state, boost exp(iy), coefficients in the m=1 sector.
for cutoff in (1, 4, 16, 64, 256):
    mass = sum((F(4, (1-2*n)**2) for n in range(-cutoff, cutoff+1)), F(0))
    energy = sum((F(4*(1+4*n*n), (1-2*n)**2)
                  for n in range(-cutoff, cutoff+1)), F(0))
    assert energy >= 4*(1+F(3*cutoff, 2))
    lo, hi = interval_div_pi(energy, 2)
    assert lo > 2  # Euclidean form covariance would give exactly 2.
    output["cylinder_boost"].append({"cutoff": cutoff,
        "mass": show(interval_div_pi(mass, 2)),
        "energy": show((lo, hi)),
        "proved_linear_lower_bound": show(interval_div_pi(4*(1+F(3*cutoff, 2)), 2))})

# Square ground state, same boost exp(iy). Exact mass 1, energy 3.
for cutoff in (3, 7, 15, 31, 63, 127):
    mass_sum = sum((F(64, n*n*(n*n-4)**2)
                    for n in range(1, cutoff+1, 2)), F(0))
    energy_sum = sum((F(64*(1+n*n), n*n*(n*n-4)**2)
                      for n in range(1, cutoff+1, 2)), F(0))
    factor = (1-F(4, (cutoff+1)**2))**-2
    mass_tail = F(64, 5*cutoff**5)*factor
    energy_tail = F(128, 3*cutoff**3)*factor
    mass_iv = (F(1,4)+mass_sum/PI_HI**2,
               F(1,4)+(mass_sum+mass_tail)/PI_LO**2)
    energy_iv = (F(5,4)+energy_sum/PI_HI**2,
                 F(5,4)+(energy_sum+energy_tail)/PI_LO**2)
    assert mass_iv[0] < 1 < mass_iv[1]
    assert energy_iv[0] < 3 < energy_iv[1]
    output["square_boost"].append({"cutoff": cutoff,
        "mass_with_tail": show(mass_iv), "energy_with_tail": show(energy_iv)})

# f=u_11^2 on (0,pi)^2: c_rs=128/[pi^3 r s(r^2-4)(s^2-4)]
# for positive odd r,s. The first three exact moments are 9/(4pi^2),
# 6/pi^2, and 32/pi^2. Higher moments are not assigned finite tails.
exact_constants = [F(9,4), F(6), F(32)]
for cutoff in (7, 15, 31, 63):
    sums = [sum((F(n**(2*a), n*n*(n*n-4)**2)
                 for n in range(1, cutoff+1, 2)), F(0)) for a in range(4)]
    factor = (1-F(4, (cutoff+1)**2))**-2
    tails = [factor*F(1, (5-2*a)*cutoff**(5-2*a)) for a in range(3)]
    entries = []
    for m in range(3):
        partial = 16384*sum((comb(m,a)*sums[a]*sums[m-a]
                            for a in range(m+1)), F(0))
        upper = 16384*sum((comb(m,a)*(sums[a]+tails[a])*(sums[m-a]+tails[m-a])
                          for a in range(m+1)), F(0))
        interval = (partial/PI_HI**6, upper/PI_LO**6)
        target = interval_div_pi(exact_constants[m], 2)
        assert interval[0] < target[0] <= target[1] < interval[1]
        entries.append({"order": m, "with_tail": show(interval), "target": show(target)})
    third = 16384*sum((comb(3,a)*sums[a]*sums[3-a] for a in range(4)), F(0))
    output["square_product_moments"].append({"cutoff": cutoff,
        "finite_moments": entries,
        "third_moment_partial_only": show(interval_div_pi(third, 6))})

path = Path(__file__).with_suffix(".json")
path.write_text(json.dumps(output, indent=2)+"\n")
print("Exact checks passed; wrote", path.name)
print("Cylinder boost energy at cutoff 1:", output["cylinder_boost"][0]["energy"]["decimal_for_display"])
print("Square boost energy at cutoff 127:", output["square_boost"][-1]["energy_with_tail"]["decimal_for_display"])
