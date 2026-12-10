#!/usr/bin/env python3
"""Exact sector constants and conditional adaptive-cutoff budgets.

This verifies arithmetic only; the analytic reductions are in RESULT.md.
It does not certify numerical values of the phase-error/onset constants.
No files are written; JSON is printed for an explicit retained receipt.
"""
from fractions import Fraction as F
from pathlib import Path
import hashlib
import json
import math
import platform
import mpmath
from mpmath import iv

iv.dps = 100


def require(value, name):
    if not value:
        raise ArithmeticError(name)


def fraction_checks():
    h = F(1, 10000)
    pi_lo, pi_hi = F(25, 8), F(22, 7)
    checks = {}

    def check(name, left, right):
        require(left < right, name)
        checks[name] = {"left": str(left), "right": str(right),
                        "positive_margin": str(right-left)}

    check("curvature_bound", 1/(4*(1-h)**2), F(1))
    check("ground_frequency", F(1)+h*h, F(9, 4))
    check("T_ceiling", F(1, 3)+h**3/2, F(17, 50))
    check("trapezoid_cost", pi_hi*(1+2*h)*(1+3*h)/6, F(1))
    check("interface_cost", 4/pi_lo+(1+2*h)/6, F(2))
    check("extra_width_cost_squared", 9*F(17, 50), pi_lo)
    check("half_circle_threshold", 1/pi_lo, (1-h)/2)
    check("low_sqrt_squared", F(1, 24), F(21, 100)**2)
    check("low_positive_budget", F(3, 256)+F(21, 100), F(9, 40))
    check("B_at_first_cut", F(99), F(9998, 32)/pi_hi)
    check("B_at_second_cut", F(625), F(9998, 5)/pi_hi)
    check("inverse_sqrt2_first_squared", F(1, 2), F(5, 7)**2)
    check("inverse_sqrt2_second_squared", F(1, 2), F(3, 4)**2)
    check("sqrt99_lower_squared", F(99, 10)**2, F(99))
    check("sqrt99_upper_squared", F(99), F(100))
    exp_partial = sum(F(13, 8)**j/math.factorial(j) for j in range(6))
    check("log5_via_positive_exponential_series", F(5), exp_partial)
    check("log25over2", 2*F(13, 8)-F(2, 3), F(13, 5))
    check("E99_bound", (1+F(5, 7)+F(13, 8))/F(99, 10), F(17, 50))
    check("E625_bound", (1+F(3, 4)+F(13, 5))/25, F(9, 50))
    check("middle_sqrt_squared", F(1, 15), F(13, 50)**2)
    check("middle_positive_budget", F(3, 40)+2*F(13, 50), F(3, 5))
    check("upper_sqrt_squared", F(17, 150), F(27, 80)**2)
    check("low_final_budget", -F(1, 40)+F(21, 4)*h, -F(1, 100))
    check("middle_final_budget", -F(3, 50)+F(283, 50)*h, -F(1, 100))
    check("upper_final_budget", -F(7, 400)+F(291, 50)*h, -F(1, 100))
    # (1+v)^2-4(1-v)^2*v*(2+v) = (1-3v)^2+4v^2(1-v^2).
    lhs = [1, -6, 13, 0, -4]
    rhs = [1, -6, 9+4, 0, -4]
    require(lhs == rhs, "quarter-deficit polynomial identity")
    return {"checks": checks, "quarter_deficit_polynomial": lhs,
            "pi_enclosure_used": [str(pi_lo), str(pi_hi)],
            "number_of_strict_rational_checks": len(checks)}


def format_iv(value):
    return str(value)


c = 2*iv.atan2(3, 2)/iv.pi - iv.mpf(1)/2
a = 99/(5*iv.pi)
beta = 4/iv.ln(iv.mpf(13)/9)


def budget(power, eta, phase_constant, continuous):
    k = iv.mpf(10)**power
    lg = iv.ln(k+2)
    real_M = beta*lg
    proposed_M = math.ceil(float(real_M.mid))
    require(proposed_M-1 < real_M and real_M < proposed_M,
            "harmonic cutoff at requested power")
    inverse_w = 64*((real_M+1)**2 if continuous else proposed_M**2)
    root = iv.sqrt(k)
    B_unit = k**(iv.mpf(1)/3)*lg**(iv.mpf(2)/3)
    low = c*eta*root - a*eta**2*inverse_w
    high = 4*c*root - 16*a*inverse_w
    if power == 18 and not continuous:
        require(high < 0, "sharper-profile cutoff obstruction at 10^18")
    B = phase_constant*B_unit
    eligible = bool(8*inverse_w <= root)
    thin_eligible = bool(eta/root <= iv.mpf(1)/10000)
    passed = bool(low > B and high > B and eligible and thin_eligible)
    return {"power": power, "M": proposed_M,
            "continuous_majorant": continuous,
            "C": str(phase_constant), "eta": format_iv(eta),
            "low_endpoint_C_capacity": format_iv(low/B_unit),
            "high_endpoint_C_capacity": format_iv(high/B_unit),
            "low_endpoint_margin": format_iv(low-B),
            "high_endpoint_margin": format_iv(high-B),
            "eligibility_ratio": format_iv(8*inverse_w/root),
            "sector_thinness_at_lower_shell": thin_eligible,
            "all_conditions_pass": passed}


def cutoff_tables():
    etas = {"old_sector": iv.mpf(1)/1000,
            "audited_sector": iv.sqrt(iv.mpf(1)/3)}
    pointwise = {}
    conditional_rays = {}
    for name, eta in etas.items():
        pointwise[name] = [budget(power, eta, 0, False)
                           for power in (18, 19, 20, 23, 27, 30)]
        conditional_rays[name] = []
        for C in (1, 10, 100, 1000):
            for power in range(8, 100):
                row = budget(power, eta, C, True)
                if row["all_conditions_pass"]:
                    conditional_rays[name].append(row)
                    break
            else:
                raise ArithmeticError("search range exhausted")
    return {"c": format_iv(c), "a": format_iv(a),
            "pointwise_endpoint_capacities": pointwise,
            "conditional_full_ray_sufficient_decades": conditional_rays,
            "scope": "Assumes actual shell constant C no larger than the tested C and K_t,K_L no larger than 10^power. Neither assumption is certified here. Continuous majorant and analytic monotonicity, not point sampling, justify the whole-ray implication."}


def cluster_obstruction():
    # Both eigenvalues initially exceed threshold zero; a traceless coupling
    # moves exactly one below it. Trace conservation is not count conservation.
    A = [[F(1), F(0)], [F(0), F(2)]]
    B = [[F(0), F(2)], [F(2), F(0)]]
    perturbed_det = F(1)*2-F(2)**2
    require(perturbed_det < 0, "cluster count leakage")
    return {"unperturbed": [[str(x) for x in row] for row in A],
            "traceless_coupling": [[str(x) for x in row] for row in B],
            "perturbed_determinant": str(perturbed_det),
            "count_at_zero_before": 0, "count_at_zero_after": 1,
            "scope": "Finite-dimensional algebraic obstruction to inferring threshold-count cancellation from zero trace; not an annular domain counterexample."}


def provenance():
    root = Path(__file__).resolve().parents[4]
    names = [
        "research/eccentric-annuli/2026-10-15-eccentric-effective-sector-window/RESULT.md",
        "research/eccentric-annuli/2026-10-15-eccentric-thin-window/RESULT.md",
        "research/circular-holes/2026-10-14-proof-synthesis/thin-escape/thin_escape.tex",
        "research/circular-holes/2026-10-14-proof-synthesis/thin-escape/AUDIT.md",
        "research/eccentric-annuli/2026-10-15-eccentric-geometric-routes/RESULT.md",
        "research/eccentric-annuli/2026-10-15-eccentric-effective-strips/RESULT.md",
        "research/eccentric-annuli/2026-10-16-eccentric-retained-phases/eccentric_annuli_research_notes.tex",
    ]
    return {name: hashlib.sha256((root/name).read_bytes()).hexdigest()
            for name in names}


if __name__ == "__main__":
    result = {"date": "2026-10-16", "python": platform.python_version(),
              "mpmath": mpmath.__version__, "interval_dps": iv.dps,
              "sector_exact_arithmetic": fraction_checks(),
              "adaptive_cutoff": cutoff_tables(),
              "cluster_threshold_obstruction": cluster_obstruction(),
              "read_source_sha256": provenance()}
    print(json.dumps(result, indent=2))
