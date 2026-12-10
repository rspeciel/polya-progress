"""Compare annular Dirichlet counts with the relative unitary's numerical winding.

Floating-point diagnostic, including a deliberate angular cutoff and convergence checks.
The count uses separated Bessel determinants. No domain discretization is used.
"""
import json
import math
from pathlib import Path
import sys
import numpy as np
sys.dont_write_bytecode = True
from relative_transport import libm, bisect, unitary, truncation_bound


def annular_roots(s, tmax):
    roots = []
    # If n >= tmax, n^2/r^2 >= 1 throughout the annulus, excluding energy 1.
    for n in range(math.ceil(tmax)):
        j, y = libm.jn(n, s), libm.yn(n, s)
        # Rescale coefficients to avoid unnecessary overflow.
        norm = max(abs(j), abs(y))
        j, y = j / norm, y / norm
        fn = lambda t: j * libm.yn(n, t) - y * libm.jn(n, t)
        lo = s + 1e-7
        flo = fn(lo)
        while lo < tmax:
            hi = min(lo + 0.08, tmax)
            fhi = fn(hi)
            if flo * fhi < 0:
                roots.append((bisect(fn, lo, hi), 1 if n == 0 else 2, n))
            lo, flo = hi, fhi
    return sorted(roots)


def numerical_winding(us, t, s, n, quadrature):
    q = us.conj().T @ unitary(t, n, quadrature)[0]
    angles = np.angle(np.linalg.eigvals(q))
    raw = []
    for tolerance in (1e-7, 1e-8, 1e-9):
        selected = angles[np.abs(angles) > tolerance]
        positive_lifts = selected + 2 * math.pi * (selected < 0)
        m = (math.pi * (t * t - s * s) / 2 - positive_lifts.sum()) / (2 * math.pi)
        raw.append(float(m))
    return {"winding_rounded": round(raw[-1]), "winding_raw_by_threshold": raw,
            "negative_phase_closest_to_zero": float(max(angles[angles < -1e-8], default=-math.pi)),
            "unitarity_error": float(np.linalg.norm(q.conj().T @ q - np.eye(n), 2))}


def main():
    data = {"kind": "floating-point diagnostic, not a certified count comparison", "cases": []}
    for s in (0.25, 1.0, 3.0, 6.0, 10.0):
        tmax = s + 16
        roots = annular_roots(s, tmax)
        n, quadrature = 80, 160
        us = unitary(s, n, quadrature)[0]
        cumulative = 0
        tests = []
        for t, multiplicity, angular_order in roots:
            cumulative += multiplicity
            result = numerical_winding(us, t + 1e-6, s, n, quadrature)
            result.update({"t": t, "angular_order": angular_order,
                           "annular_count": cumulative, "multiplicity": multiplicity,
                           "difference": result["winding_rounded"] - cumulative})
            tests.append(result)
        case = {"s": s, "tmax": tmax, "dimension": n, "quadrature_order": quadrature,
                "exact_arithmetic_tail_bound_at_tmax": truncation_bound(s, n) + truncation_bound(tmax, n),
                "tests": tests}
        data["cases"].append(case)
        print(s, len(roots), "resonances; minimum numerical surplus", min(t["difference"] for t in tests), flush=True)
    Path(__file__).with_name("compare_counts_results.json").write_text(json.dumps(data, indent=2) + "\n")


if __name__ == "__main__":
    main()
