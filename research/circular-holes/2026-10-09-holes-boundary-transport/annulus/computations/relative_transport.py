"""Annular relative-transport diagnostics; finite sections of the exact positive perturbation.

Requires Python 3 and NumPy. Bessel functions use the platform C math library.
This is floating-point evidence, not interval certification.
"""
import ctypes
import json
import math
from pathlib import Path
import numpy as np

libm = ctypes.CDLL(None)
for name in ("jn", "yn"):
    fn = getattr(libm, name)
    fn.argtypes = (ctypes.c_int, ctypes.c_double)
    fn.restype = ctypes.c_double


def bisect(fn, lo, hi, iterations=60):
    flo = fn(lo)
    assert flo * fn(hi) < 0
    for _ in range(iterations):
        mid = (lo + hi) / 2
        fm = fn(mid)
        if flo * fm > 0:
            lo, flo = mid, fm
        else:
            hi = mid
    return (lo + hi) / 2


def annular_ground_outer(s):
    j, y = libm.jn(0, s), libm.yn(0, s)
    return bisect(lambda t: j * libm.yn(0, t) - y * libm.jn(0, t),
                  s + math.pi / 2, s + math.pi)


def b_vector(t, n):
    if t == 0:
        v = np.zeros(n)
        v[0] = 1
        return v
    return np.array([2 * (j + 1) / t * libm.jn(j + 1, t)
                     for j in range(n)])


def perturbation(t, n, quadrature):
    x, w = np.polynomial.legendre.leggauss(quadrature)
    r = t * (x + 1) / 2
    weights = t * w / 2 * r / 2
    vectors = np.array([b_vector(z, n) for z in r])
    return (vectors.T * weights) @ vectors


def unitary(t, n=40, quadrature=100):
    a = np.diag(np.arange(n, dtype=float)) - perturbation(t, n, quadrature)
    lam, vec = np.linalg.eigh(a)
    u = (vec * np.exp(-2j * math.pi * lam)) @ vec.T
    return u, lam, vec


def relative(s, t, n=40, quadrature=100):
    us = unitary(s, n, quadrature)[0]
    ut = unitary(t, n, quadrature)[0]
    q = us.conj().T @ ut
    return q


def truncation_bound(t, n):
    # ||Q-Q_N|| <= eps(s,N)+eps(t,N), with eps below, in exact arithmetic.
    ratio = t * t / (4 * (n + 1) ** 2)
    assert ratio < 1
    log_tail = (2 * n * math.log(t / 2) - 2 * math.lgamma(n + 1)
                + t * t / (2 * (n + 2)) - math.log1p(-ratio))
    trb = t * t / 4
    tail = trb * math.exp(log_tail)
    return 4 * math.pi * math.sqrt(trb * tail)


def generator(t, n=40, quadrature=100):
    _, lam, vec = unitary(t, n, quadrature)
    coeff = vec.T @ b_vector(t, n)
    delta = lam[:, None] - lam[None, :]
    # Integral_0^{2pi} exp(i x delta) dx, with its continuous diagonal value.
    factor = 2 * math.pi * np.exp(1j * math.pi * delta) * np.sinc(delta)
    return t / 2 * (coeff[:, None] * coeff[None, :]) * factor


def main():
    result = {"kind": "floating-point diagnostics; no interval certificate", "cases": []}
    for s in (0.25, 1.0, 3.0):
        t0 = annular_ground_outer(s)
        for n, quadrature in ((32, 80), (48, 120), (64, 160)):
            item = {"s": s, "annular_ground_t": t0, "slit_ground_t": s + math.pi,
                    "dimension": n, "quadrature_order": quadrature,
                    "exact_arithmetic_tail_bound": truncation_bound(s, n) + truncation_bound(t0, n),
                    "samples": []}
            for name, t in (("before_annular", t0 - 1e-4), ("annular", t0),
                            ("after_annular", t0 + 1e-4), ("before_slit", s + math.pi - 1e-4),
                            ("slit", s + math.pi), ("after_slit", s + math.pi + 1e-4)):
                q = relative(s, t, n, quadrature)
                theta = np.angle(np.linalg.eigvals(q))
                significant = sorted(float(v) for v in theta if abs(v) > 1e-8)
                item["samples"].append({"name": name, "t": t,
                                         "principal_angles_above_1e-8": significant,
                                         "unitarity_error": float(np.linalg.norm(q.conj().T @ q - np.eye(n), 2))})
            result["cases"].append(item)
    result["generator_norms"] = [{"t": t, "operator_norm": float(np.linalg.eigvalsh(generator(t))[-1]),
                                   "trace": float(np.trace(generator(t)).real)}
                                  for t in (0.25, 0.5, 1., 2., 3., 4., 6., 10.)]
    output = Path(__file__).with_name("relative_transport_results.json")
    output.write_text(json.dumps(result, indent=2) + "\n")
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
