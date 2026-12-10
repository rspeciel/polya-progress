#!/usr/bin/env python3
"""Prescribed floating screen, not a continuum or interval certificate."""
from pathlib import Path
from fractions import Fraction
import hashlib
import json
import math

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[4]
spec = json.loads((HERE / "SCREEN_SPEC.json").read_text())
source = ROOT / spec["data"]
assert hashlib.sha256(source.read_bytes()).hexdigest() == spec["data_sha256"]
data = json.loads(source.read_text())
n, den = data["n"], data["data_denominator"]
arrays = [[v / den for v in row] for row in data["values"]]
mu = [v / den for v in data["mu"]]
shifts = [v / 16 for v in data["shifts_numerators_over_16"]]
cost_exact = Fraction(sum((3*i+1)*row[i] + (3*i+2)*row[i+1]
                         for row in data["values"] for i in range(3*n)),
                      3*n*n*den)
assert cost_exact / Fraction(*data["rho"]) == Fraction(
    data["cost_numerator"], data["cost_denominator"])
cost = float(cost_exact)
a, d = float(Fraction(spec["a"])), float(Fraction(spec["d"]))
constant = 1 + a**3 + d
kappa = float(Fraction(spec["target_coefficient"])) / 4


def spline(values, x):
    if x < 0 or x > (len(values)-1)/n:
        return 0.0
    position = x*n
    index = int(math.floor(position))
    if index >= len(values)-1:
        return values[-1]
    fraction = position-index
    return values[index]*(1-fraction) + values[index+1]*fraction


def base(q, s):
    value = spline(arrays[0], q) + spline(mu, s)*(q*q-s*s)
    for tau, weights in zip(shifts, arrays[1:]):
        shift = math.sqrt(s*s+tau)
        plus, minus = q+shift, abs(q-shift)
        value += (plus*(plus*plus+tau)*spline(weights, plus)
                  + minus*(minus*minus+tau)*spline(weights, minus)) / (
                      2*q*(s*s+tau))
    return value


grid = []
for k in range(spec["q_grid"]["numerator_first"],
               spec["q_grid"]["numerator_last"]+1):
    for ell in range(spec["s_grid"]["numerator_first"],
                     spec["s_grid"]["numerator_last"]+1):
        q = k/spec["q_grid"]["denominator"]
        s = ell/spec["s_grid"]["denominator"]
        value = base(q, s)
        grid.append((k, ell, q, s, value, value-kappa*cost))

baseline = min(grid, key=lambda point: point[4])
outcomes = []
for c_text in spec["c"]:
    for radius_text in spec["R"]:
        c, radius = float(Fraction(c_text)), float(Fraction(radius_text))
        integral = c**3*radius
        tangent = [3*c*c*(1+a*p[2]**2)*(p[2]**2 <= radius)
                   - constant+d*p[3]**2 for p in grid]
        negative = [(v-2*kappa*integral, p) for p, v in zip(grid, tangent)
                    if p[5] < 0]
        witness = min(negative, key=lambda pair: pair[0]) if negative else None
        trials = []
        for eta_text in spec["eta"]:
            eta = float(Fraction(eta_text))
            index = min(range(len(grid)),
                        key=lambda i: grid[i][4]+eta*tangent[i])
            rho_grid = grid[index][4]+eta*tangent[index]
            new_cost = cost+2*eta*integral
            trials.append({"eta": eta_text, "rho_grid": rho_grid,
                           "cost": new_cost,
                           "optimistic_coefficient": 4*rho_grid/new_cost,
                           "minimizer_k_ell": list(grid[index][:2]),
                           "sampled_target_margin": rho_grid-kappa*new_cost})
        outcomes.append({"c": c_text, "R": radius_text, "J": integral,
                         "rejection_point": None if witness is None else {
                             "k_ell": list(witness[1][:2]),
                             "A": witness[1][5], "B_h": witness[0],
                             "excludes_all_eta_if_certified": witness[0] <= 0},
                         "trials": trials})

result = {"status": "floating_diagnostic_only", "spec": "SCREEN_SPEC.json",
          "script_sha256": hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
          "data_sha256": spec["data_sha256"], "grid_points": len(grid),
          "raw_cost_exact": str(cost_exact), "baseline_rho_grid": baseline[4],
          "baseline_optimistic_coefficient": 4*baseline[4]/cost,
          "baseline_minimizer_k_ell": list(baseline[:2]), "outcomes": outcomes,
          "limits": "No directed rounding or continuum verification. A finite minimum is an upper bound on the true infimum only for exact evaluations; these are floating evaluations. No eigenvalue coefficient is certified."}
(HERE / "screen.json").write_text(json.dumps(result, indent=2)+"\n")
best = max((trial["optimistic_coefficient"], row["c"], row["R"], trial["eta"])
           for row in outcomes for trial in row["trials"])
print(json.dumps({"status": result["status"], "grid_points": len(grid),
                  "tangents": len(outcomes), "trials": sum(len(r["trials"]) for r in outcomes),
                  "best_optimistic_coefficient_and_parameters": best,
                  "all_eta_rejections_if_certified": sum(
                      r["rejection_point"] is not None and
                      r["rejection_point"]["excludes_all_eta_if_certified"]
                      for r in outcomes)}, indent=2))
