#!/usr/bin/env python3
"""Full coupled-interface finite Gram diagnostics, using only standard Python.

Every retained two-edge block is diagonalized as a block. All omitted channels
have the analytic lower bound proved in RESULT.md. Floating matrix spectra below
are diagnostics, not interval inertia certificates. Exact rational separated
counts and equal-width chain counts are also checked. Writes only chain_checks.json
beside this script; imports no original source or solver.
"""
from __future__ import annotations

from fractions import Fraction as F
import json
import math
from pathlib import Path


def jacobi_values(matrix):
    a = [list(row) for row in matrix]
    n = len(a)
    for iteration in range(max(1, 100*n*n)):
        off, p, q = max(((abs(a[i][j]), i, j)
                         for i in range(n) for j in range(i+1, n)), default=(0, 0, 0))
        if off < 1e-13:
            return sorted(a[i][i] for i in range(n)), off, iteration
        tau = (a[q][q]-a[p][p])/(2*a[p][q])
        t = math.copysign(1, tau)/(abs(tau)+math.sqrt(1+tau*tau))
        c = 1/math.sqrt(1+t*t)
        s = t*c
        apq = a[p][q]
        a[p][p] -= t*apq
        a[q][q] += t*apq
        a[p][q] = a[q][p] = 0.
        for i in range(n):
            if i not in (p, q):
                aip, aiq = a[i][p], a[i][q]
                a[i][p] = a[p][i] = c*aip-s*aiq
                a[i][q] = a[q][i] = s*aip+c*aiq
    raise AssertionError("Jacobi iteration did not converge")


def sin_inner(width1, bottom1, m, width2, bottom2, n, lower, upper):
    a, b = math.pi*m/width1, math.pi*n/width2
    def integral_cos(freq, phase):
        if abs(freq) < 1e-12:
            return (upper-lower)*math.cos(phase)
        return (math.sin(freq*upper+phase)-math.sin(freq*lower+phase))/freq
    return (integral_cos(a-b, -a*bottom1+b*bottom2)
            - integral_cos(a+b, -a*bottom1-b*bottom2))/math.sqrt(width1*width2)


def block_eigenvalues(length, width, mode, energy):
    """Return d/pi, symmetric eigenvalue/pi, antisymmetric eigenvalue/pi."""
    diff = energy-(mode/width)**2
    if abs(diff) < 1e-12:
        return 1/(math.pi*length), 0., 2/(math.pi*length)
    if diff > 0:
        p = math.sqrt(diff)
        x = math.pi*length*p
        assert abs(math.sin(x)) > 1e-10, "piece Dirichlet pole"
        d = p/math.tan(x)
        return d, -p*math.tan(x/2), p/math.tan(x/2)
    kappa = math.sqrt(-diff)
    x = math.pi*length*kappa
    d = kappa/math.tanh(x)
    return d, kappa*math.tanh(x/2), kappa/math.tanh(x/2)


def separated_count(length, width, energy):
    modes = []
    p = 1
    while F(p*p)/length**2 < energy:
        q = 1
        while F(p*p)/length**2+F(q*q)/width**2 <= energy:
            val = F(p*p)/length**2+F(q*q)/width**2
            assert val != energy, "exact piece Dirichlet pole"
            modes.append([p, q, str(val)])
            q += 1
        p += 1
    return modes


def chain_case(name, lengths, widths, bottoms, energy, cutoffs, signed=False):
    n = len(lengths)
    assert n >= 2 and len(widths) == len(bottoms) == len(cutoffs) == n
    intervals = [(float(b), float(b+w)) for b, w in zip(bottoms, widths)]
    overlaps = [(max(intervals[j][0], intervals[j+1][0]),
                 min(intervals[j][1], intervals[j+1][1])) for j in range(n-1)]
    assert all(a < b for a, b in overlaps)
    caps = []
    for j in range(n):
        ell, width = float(lengths[j]), float(widths[j])
        assert ((cutoffs[j]+1)/width)**2 > float(energy)
        vals = block_eigenvalues(ell, width, cutoffs[j]+1, float(energy))
        caps.append(vals[0] if j in (0, n-1) else vals[1])
    edge_weights = [caps[j]+caps[j+1] for j in range(n-1)]
    features = []
    for j in range(n):
        ell, width = float(lengths[j]), float(widths[j])
        for mode in range(1, cutoffs[j]+1):
            d, sym, anti = block_eigenvalues(ell, width, mode, float(energy))
            if j in (0, n-1):
                choices = [("terminal", d, {0 if j == 0 else n-2: 1.})]
            else:
                choices = [("symmetric", sym, {j-1: 1/math.sqrt(2), j: 1/math.sqrt(2)}),
                           ("antisymmetric", anti, {j-1: 1/math.sqrt(2), j: -1/math.sqrt(2)})]
            for kind, eigenvalue, coefficients in choices:
                correction = eigenvalue-caps[j]
                weight = abs(correction) if signed else max(-correction, 0.)
                if weight:
                    features.append({"piece": j, "mode": mode, "kind": kind,
                                     "weight_over_pi": weight,
                                     "signature": 1 if correction > 0 else -1,
                                     "block_eigenvalue_over_pi": eigenvalue,
                                     "edge_coefficients": coefficients})
    gram = []
    for left in features:
        row = []
        for right in features:
            j, k = left["piece"], right["piece"]
            value = 0.
            for edge in set(left["edge_coefficients"]) & set(right["edge_coefficients"]):
                lower, upper = overlaps[edge]
                value += left["edge_coefficients"][edge]*right["edge_coefficients"][edge]/edge_weights[edge]*sin_inner(
                    float(widths[j]), float(bottoms[j]), left["mode"],
                    float(widths[k]), float(bottoms[k]), right["mode"], lower, upper)
            row.append(math.sqrt(left["weight_over_pi"]*right["weight_over_pi"])*value)
        gram.append(row)
    assert all(abs(gram[i][j]-gram[j][i]) < 1e-12
               for i in range(len(gram)) for j in range(len(gram)))
    values, residual, steps = jacobi_values(gram)
    assert min(values, default=0.) > -1e-11
    separated = [separated_count(ell, w, energy) for ell, w in zip(lengths, widths)]
    area = sum(ell*w for ell, w in zip(lengths, widths))
    signs = [feature["signature"] for feature in features]
    inertia_matrix = [[value+(signs[i] if i == j else 0.)
                       for j, value in enumerate(row)] for i, row in enumerate(gram)]
    inertia_values, inertia_residual, inertia_steps = jacobi_values(inertia_matrix)
    reference_positive = sum(sign > 0 for sign in signs)
    index = sum(value > 1e-9 for value in inertia_values)-reference_positive
    assert index >= 0
    guard = min((abs(value-1) for value in values), default=1.)
    inertia_guard = min((abs(value) for value in inertia_values), default=1.)
    assert inertia_guard > 1e-9
    return {"name": name, "lengths_exact": list(map(str, lengths)),
            "widths_exact": list(map(str, widths)), "bottoms_exact": list(map(str, bottoms)),
            "energy_over_pi_squared_exact": str(energy), "area_exact": str(area),
            "overlaps": overlaps, "cutoffs": cutoffs, "tail_caps_over_pi": caps,
            "edge_weights_over_pi": edge_weights, "features": features,
            "full_gram_matrix": gram, "floating_gram_eigenvalues": values,
            "comparison": "full signed retained blocks" if signed else "negative-part retained blocks",
            "signature_matrix_diagonal": signs, "full_inertia_matrix": inertia_matrix,
            "floating_inertia_matrix_eigenvalues": inertia_values,
            "reference_positive_index": reference_positive,
            "floating_upper_index": index, "distance_from_one": guard,
            "inertia_matrix_distance_from_zero": inertia_guard,
            "jacobi_final_max_off_diagonal": residual, "jacobi_steps": steps,
            "inertia_jacobi_final_max_off_diagonal": inertia_residual,
            "inertia_jacobi_steps": inertia_steps,
            "separated_modes_exact": separated, "separated_count": sum(map(len, separated)),
            "floating_count_upper_comparison": sum(map(len, separated))+index,
            "weyl_budget_display": float(area*energy)*math.pi/4,
            "evidence": "exact rational geometry and piece counts; floating Gram evaluation, not interval inertia"}


def equal_width_controls():
    rows = []
    p = 2*math.pi/5
    d, off = 2*p/math.tan(p), -p/math.sin(p)
    assert d > 0
    for n in (2, 3, 4, 5, 6, 10, 20, 100):
        # Exact negative-index comparison: cos(j*pi/n)>cos(2*pi/5) iff 5*j<2*n.
        count = sum(5*j < 2*n for j in range(1, n))
        assert count == (2*n-1)//5
        zero = int((2*n) % 5 == 0)
        vals = [d+2*off*math.cos(j*math.pi/n) for j in range(1, n)]
        assert sum(v < -1e-9 for v in vals) == count
        assert sum(abs(v) < 1e-9 for v in vals) == zero
        rows.append({"squares": n, "exact_global_strict_count": count,
                     "exact_kernel_dimension": zero, "every_adjacent_pair_count": 0})
    return {"energy_over_pi_squared_exact": "29/25", "rows": rows,
            "three_square_matrix_over_p": [[2/math.tan(p), -1/math.sin(p)],
                                           [-1/math.sin(p), 2/math.tan(p)]]}


def exact_window_checks():
    # These rational bounds are used by the analytic proof, not substitutes for it.
    assert F(16, 3)-1 < F(13, 6)**2
    assert F(16, 3)-1 < F(9, 4)**2
    assert F(16, 3)-4 < F(4, 3)**2
    assert 16-F(16, 3) > 9
    assert F(41, 4)-4 == F(5, 2)**2
    assert 16-F(41, 4) > 4
    assert F(41, 4)-9 < 4
    # pi>3 gives the upper-window area budgets with a strict rational margin.
    assert F(3, 4)*F(16, 3)*3/4 == 3
    assert F(3, 4)*8*3/4 > 4
    assert F(19899,20200)-F(8,25) > F(1,2)
    return {"all_rational_window_checks_passed": True,
            "area_exact": "3/4", "analytic_proof_still_required": True}


def opposite_pole_case(delta):
    assert F(0) < delta <= F(1,100)
    delta_float = float(delta)
    width = F(1)-delta*delta
    w = float(width)
    p2_over_pi = math.sqrt(2-w**-2)
    lengths = [1+delta_float/math.pi,
               (math.pi-delta_float-delta_float**2)/(math.pi*p2_over_pi)]
    d1 = 1/math.tan(delta_float)
    d2 = -p2_over_pi/math.tan(delta_float+delta_float**2)
    c1 = math.sqrt(2)/math.tanh(math.pi*lengths[0]*math.sqrt(2))
    k2 = math.sqrt(4/w**2-2)
    c2 = k2/math.tanh(math.pi*lengths[1]*k2)
    total_cap = c1+c2
    positive, negative = d1-c1, c2-d2
    assert positive > 0 and negative > 0
    norm1_squared = sin_inner(1.,0.,1,1.,0.,1,0.,w)
    inner = sin_inner(1.,0.,1,w,0.,1,0.,w)
    gram = [[positive*norm1_squared/total_cap,
             math.sqrt(positive*negative)*inner/total_cap],
            [math.sqrt(positive*negative)*inner/total_cap,negative/total_cap]]
    inertia_matrix = [[gram[0][0]+1,gram[0][1]], [gram[1][0],gram[1][1]-1]]
    values, residual, steps = jacobi_values(inertia_matrix)
    signed_index = sum(value > 1e-9 for value in values)-1
    assert signed_index == 0 and values[0] < -1e-9
    old_exceptional = c1+d2
    assert old_exceptional < 0
    proof_lower_bound = 1/(1+delta)-delta/2-32*delta
    assert proof_lower_bound > F(1,2)
    return {"delta_exact":str(delta),"width2_exact":str(width),
            "lengths_display":lengths,"d_over_pi":[d1,d2],"tail_caps_over_pi":[c1,c2],
            "full_signed_gram_matrix":gram,"signature_matrix_diagonal":[1,-1],
            "full_inertia_matrix":inertia_matrix,"floating_inertia_eigenvalues":values,
            "floating_signed_upper_index":signed_index,
            "old_cap_exceptional_eigenvalue_over_pi":old_exceptional,
            "old_cap_negative_index":1,
            "analytic_lower_bound_over_pi_exact":str(proof_lower_bound),
            "jacobi_final_max_off_diagonal":residual,"jacobi_steps":steps,
            "evidence":"matrix values are floating; the uniform positive form bound is proved analytically in RESULT.md"}


def main():
    lengths, widths = [F(1,4), F(1,2), F(1,4)], [F(1), F(1,2), F(1)]
    specs = [
        ("centered_e21over4", [F(0),F(1,4),F(0)], F(21,4), [2,1,2]),
        ("offset_e21over4", [F(0),F(1,8),F(3,8)], F(21,4), [2,1,2]),
        ("small_overlaps_e21over4", [F(0),F(99,100),F(148,100)], F(21,4), [2,1,2]),
        ("centered_e9", [F(0),F(1,4),F(0)], F(9), [3,1,3]),
        ("offset_e9", [F(0),F(1,8),F(3,8)], F(9), [3,1,3]),
        ("centered_e10", [F(0),F(1,4),F(0)], F(10), [3,1,3]),
    ]
    cases = [chain_case(name, lengths, widths, bottoms, e, cutoffs)
             for name, bottoms, e, cutoffs in specs]
    signed_cases = [chain_case(name+"_signed", lengths, widths, bottoms, e, cutoffs, signed=True)
                    for name, bottoms, e, cutoffs in specs]
    assert cases[0]["floating_upper_index"] == 1
    assert all(c["floating_upper_index"] <= 1 for c in cases[:3])
    assert all(c["floating_upper_index"] <= 3 for c in cases[3:])
    assert all(s["floating_upper_index"] <= c["floating_upper_index"]
               for s,c in zip(signed_cases,cases))
    poles = [opposite_pole_case(delta) for delta in (F(1,100),F(3,1000),F(1,1000),F(3,10000))]
    payload = {"scope": "full coupled-chain cap diagnostics and exact elementary controls; no general Polya proof",
               "equal_width_controls": equal_width_controls(),
               "rational_window_checks": exact_window_checks(), "cases": cases,
               "signed_cases":signed_cases,"opposite_pole_cases":poles}
    out = Path(__file__).with_name("chain_checks.json")
    out.write_text(json.dumps(payload, indent=2)+"\n")
    print(json.dumps({"output": str(out), "cases": [
        {key: c[key] for key in ("name","separated_count","floating_upper_index",
                                  "inertia_matrix_distance_from_zero","weyl_budget_display")} for c in signed_cases],
        "pole_cases":[{key: c[key] for key in ("delta_exact","floating_signed_upper_index",
                 "old_cap_negative_index","analytic_lower_bound_over_pi_exact")} for c in poles]}, indent=2))


if __name__ == "__main__":
    main()
