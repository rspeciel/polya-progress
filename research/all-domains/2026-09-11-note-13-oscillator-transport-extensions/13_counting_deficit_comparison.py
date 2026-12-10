"""Reproduce Note 13's comparison with Wang--Xie, arXiv:2609.17219v1.

Run from the project root:
    python3 -B computations/13_counting_deficit_comparison.py

The default invocation only prints JSON; it writes no files. To refresh the
retained diagnostic explicitly, redirect stdout to the neighboring .json file.
Only Python's standard library is required.

Fractions below are exact rational calculations. All logarithms, exponentials,
integrals and root calculations use ordinary floating point. Sign brackets and
convergence checks are numerical diagnostics, NOT interval certificates. The
disk geometry and its lower-count formula are imported from Appendix A of the
paper; running this script does not independently audit those geometric inputs
or prove the recorded unrestricted theorem.
"""

from fractions import Fraction
import json
import math


BETA = Fraction(3214783021056, 4276707746615)
RANK = 70_000_000
RELATIVE_TOLERANCE = 2e-15
ABSOLUTE_TOLERANCE = 1e-15
MAX_ITERATIONS = 128


def rational_record(value):
    return {
        "fraction": str(value),
        "numerator": value.numerator,
        "denominator": value.denominator,
        "floating_value": float(value),
    }


def bisect(function, left, right):
    """Preserve an evaluated sign bracket and return its numerical receipt."""
    initial = [left, right]
    fleft, fright = function(left), function(right)
    assert left < right and math.isfinite(fleft) and math.isfinite(fright)
    assert fleft * fright <= 0, "Initial numerical bracket has no sign change"
    initial_values = [fleft, fright]
    iterations = 0
    while right - left > max(
        ABSOLUTE_TOLERANCE,
        RELATIVE_TOLERANCE * max(abs(left), abs(right)),
    ):
        assert iterations < MAX_ITERATIONS, "Bisection did not converge"
        middle = left + (right - left) / 2
        assert left < middle < right, "Floating-point midpoint stagnated"
        fmiddle = function(middle)
        assert math.isfinite(fmiddle)
        iterations += 1
        if fmiddle == 0:
            left = right = middle
            fleft = fright = 0.0
            break
        if fleft * fmiddle > 0:
            left, fleft = middle, fmiddle
        else:
            right, fright = middle, fmiddle
        assert fleft * fright <= 0, "Numerical sign bracket was lost"
    tolerance = max(
        ABSOLUTE_TOLERANCE,
        RELATIVE_TOLERANCE * max(abs(left), abs(right)),
    )
    assert right - left <= tolerance
    root = left + (right - left) / 2
    return {
        "root": root,
        "initial_bracket": initial,
        "initial_function_values": initial_values,
        "final_bracket": [left, right],
        "final_function_values": [fleft, fright],
        "final_width": right - left,
        "width_tolerance": tolerance,
        "iterations": iterations,
        "residual_at_root": function(root),
        "numerical_sign_bracket_and_convergence_passed": True,
    }


def positive_upper_bracket(function, left, initial_right):
    """Find a finite right endpoint with positive value by bounded doubling."""
    assert function(left) < 0
    right = initial_right
    for _ in range(MAX_ITERATIONS):
        value = function(right)
        assert math.isfinite(value)
        if value > 0:
            return right
        right *= 2
    raise ArithmeticError("Failed to find a positive upper bracket")


def paper_moment(x):
    """M_k(L)/(k W_k), with x=L/W_k, from paper equation (5.9)."""
    return x * x * (math.exp(1 / x - 1) - 0.5) if x < 1 else 0.5


def note13_moment(x):
    """Note 13's refined lower sum, with the Li--Yau continuation at x>=1."""
    assert x > 0.5
    return x * x / (4 * x - 2) if x < 1 else 0.5


def main():
    beta = float(BETA)
    threshold = BETA - BETA * BETA / (4 * BETA - 2)
    paper_threshold = beta - paper_moment(beta)
    coefficient = bisect(lambda x: paper_moment(x) - x, 0.5, 0.6)
    c2 = coefficient["root"]

    # Appendix A, equation (A.1), for the unit disk. Here W_k=4k.
    # This deliberately retains the paper's nonoptimal C=9/4.
    k = RANK
    weyl = float(4 * k)
    boundary_constant = 9 / 4
    cutoff = math.pi**2 / 4
    b = boundary_constant / 2
    e = 10 * math.pi / math.log(2)
    d0 = math.pi / 2 + 20 * math.pi * math.log2(20 / math.pi)

    def raw_count(t):
        return t / 4 - b * math.sqrt(t) * (d0 + e * math.log(t))

    def primitive(t):
        return t * t / 8 - b * t**1.5 * (
            (2 / 3) * (d0 + e * math.log(t)) - 4 * e / 9
        )

    onset_right = positive_upper_bracket(raw_count, cutoff, weyl)
    onset = bisect(raw_count, cutoff, onset_right)
    t0 = onset["root"]
    capped_count_residual = lambda t: raw_count(t) - (k - 1)
    cap_right = positive_upper_bracket(capped_count_residual, t0, weyl)
    cap = bisect(capped_count_residual, t0, cap_right)
    tc = cap["root"]
    primitive_at_onset = primitive(t0)

    def deficit_integral(energy):
        if energy <= t0:
            return 0.0
        return (
            primitive(min(energy, tc))
            - primitive_at_onset
            + (k - 1) * max(energy - tc, 0.0)
        )

    def residual(moment, energy):
        x = energy / weyl
        return moment(x) + deficit_integral(energy) / (k * weyl) - x

    # A common wide bracket avoids rounding ambiguity at either baseline root.
    paper_root = bisect(lambda energy: residual(paper_moment, energy), 0.51 * weyl, weyl)
    note13_root = bisect(lambda energy: residual(note13_moment, energy), 0.6 * weyl, weyl)
    recorded_bound = beta * weyl
    ordering = {
        "coefficient_order": 0.5 < c2 < 2 / 3 < beta < 1,
        "positive_threshold_order": 0 < float(threshold) < paper_threshold,
        "disk_order": (
            c2 * weyl
            < paper_root["root"]
            < note13_root["root"]
            < recorded_bound
            < weyl
        ),
    }
    assert all(ordering.values()), "A broad comparison ordering failed"

    output = {
        "status": "PASS: rational arithmetic and floating diagnostic checks",
        "scope": {
            "exact": "Fraction arithmetic for beta and both Note 13 threshold normalizations",
            "floating": "All paper constants, Appendix A integrations and bisection results",
            "interval_certificate": False,
            "fresh_geometry_audit": False,
            "fresh_unrestricted_theorem_audit": False,
            "limitation": "Numerical sign brackets are not outward-rounded enclosures or rigorous spectral certificates",
        },
        "sources": {
            "paper": "https://arxiv.org/abs/2609.17219v1",
            "paper_locators": "Theorem 4.2; equation (5.9); Theorem 5.3; Appendix A, equation (A.1) and its antiderivative",
            "project_moment": "notes/foundations/13_oscillator_transport_extensions.tex, refined oscillator-transport inequality",
            "recorded_coefficient": "research/proof-synthesis/polya_research_synthesis.tex; September 12 multishift audit",
        },
        "reproduction": {
            "command": "python3 -B computations/13_counting_deficit_comparison.py",
            "dependencies": "Python standard library only",
            "default_writes_files": False,
            "method": "Analytic antiderivative; floating sign-bracketed bisection; no quadrature",
            "relative_width_tolerance": RELATIVE_TOLERANCE,
            "absolute_width_tolerance": ABSOLUTE_TOLERANCE,
            "maximum_iterations": MAX_ITERATIONS,
        },
        "normalization": {
            "W_k": "4*pi*k/A",
            "x": "L/W_k",
            "beta": rational_record(BETA),
            "recorded_coefficient_in_units_of_pi": rational_record(4 * BETA),
            "paper_moment_over_kW": "x^2*(exp(1/x-1)-1/2) for x<1; 1/2 for x>=1",
            "note13_moment_over_kW": "x^2/(4*x-2) for 1/2<x<1; 1/2 for x>=1",
            "strict_improvement_criterion": "J_k(beta*W_k)/(k*W_k) must strictly exceed the relevant threshold",
        },
        "thresholds": {
            "note13_formula_over_kW": "beta-beta^2/(4*beta-2)",
            "note13_over_kW": rational_record(threshold),
            "note13_over_kL": rational_record(threshold / BETA),
            "paper_over_kW": paper_threshold,
            "paper_over_kL": paper_threshold / beta,
        },
        "paper_baseline": {
            "coefficient_c2": c2,
            "coefficient_in_units_of_pi": 4 * c2,
            "bisection": coefficient,
        },
        "disk_appendix_A": {
            "parameters": {
                "domain": "unit disk",
                "area": "pi",
                "perimeter": "2*pi",
                "inradius": 1,
                "k": k,
                "alpha_2": "1/4",
                "C": "9/4",
                "cutoff": "pi^2/4",
                "cutoff_value": cutoff,
                "geometric_cutoff_d": "pi/(2*sqrt(t)) for t>pi^2/4",
                "nu": "0 for t<=pi^2/4; max(0,t/4-(C/2)*sqrt(t)*(pi/2+20*pi*log2(20*sqrt(t)/pi))) otherwise",
                "integrand": "min(k-1,nu(t))",
                "b": b,
                "e": e,
                "d0": d0,
                "primitive": "A(t)=t^2/8-b*t^(3/2)*((2/3)*(d0+e*log(t))-4*e/9)",
                "J": "0 for L<=t0; A(min(L,tc))-A(t0)+(k-1)*max(L-tc,0) otherwise",
                "pi_used": math.pi,
            },
            "count_onset_bisection": onset,
            "count_cap_bisection": cap,
            "paper_hybrid_bisection": paper_root,
            "note13_hybrid_bisection": note13_root,
            "values": {
                "paper_baseline": c2 * weyl,
                "paper_hybrid": paper_root["root"],
                "note13_hybrid": note13_root["root"],
                "recorded_unrestricted_lower_bound": recorded_bound,
                "W_k": weyl,
            },
        },
        "broad_ordering_checks": ordering,
    }
    print(json.dumps(output, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
