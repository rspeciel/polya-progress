"""Floating point checks of chiral boundary phases. No interval enclosures.

Uses the system C math library (jn, yn) on macOS or Linux.
Usage: python3 chiral_diagnostic.py, optionally followed by --scan.
Annular radii are (a, 1); k is the outer radius in wavelength units.
"""
import argparse
import ctypes
import ctypes.util
import math

libm = ctypes.CDLL(ctypes.util.find_library("m") or None)
J, Y = libm.jn, libm.yn
for bessel in (J, Y):
    bessel.argtypes = [ctypes.c_int, ctypes.c_double]
    bessel.restype = ctypes.c_double


def weight(x):
    return 2 / math.pi * (math.atan(x) - x / (1 + x*x))


def values(k, a, cutoff):
    outer_j = [J(m, k) for m in range(cutoff + 1)]
    if not a:
        ratios = [v/u for u, v in zip(outer_j, outer_j[1:]) if u and v]
        return outer_j[:-1], sum(weight(r if r > 0 else -1/r) for r in ratios)
    outer_y = [Y(m, k) for m in range(cutoff + 1)]
    inner_j = [J(m, a*k) for m in range(cutoff + 1)]
    inner_y = [Y(m, a*k) for m in range(cutoff + 1)]
    determinants = []
    phases = 0
    for m in range(cutoff):
        c = outer_j[m]*inner_y[m] - inner_j[m]*outer_y[m]
        determinants.append(c)
        if not math.isfinite(c) or c == 0:
            raise ArithmeticError("Bessel overflow or a radial pole; reduce cutoff or change grid.")
        outer = k*(outer_y[m+1]*inner_j[m] - outer_j[m+1]*inner_y[m])/c
        inner = k*(outer_j[m]*inner_y[m+1] - outer_y[m]*inner_j[m+1])/c
        off = 2/(math.pi*math.sqrt(a)*c)
        spread = math.hypot(outer-inner, 2*off)
        large = (outer+inner+math.copysign(spread, outer+inner))/2
        small = (outer*inner - off*off)/large
        for eigenvalue in (large, small):
            phases += weight(k/eigenvalue if eigenvalue > 0 else -eigenvalue/k)
    return determinants, phases


def annulus(k, a, cutoff, steps, start=.4, track=False):
    """Count low radial roots by sampled sign changes; no root enclosure."""
    previous, _ = values(start, a, cutoff)
    n = 0
    largest = -math.inf
    for j in range(1, steps + 1):
        x = start + (k-start)*j/steps
        current, remainder = values(x, a, cutoff)
        for m, (old, new) in enumerate(zip(previous, current)):
            if (old < 0) != (new < 0):
                n += 1 if m == 0 else 2
        previous = current
        if track and x >= .84:
            largest = max(largest, n+remainder-(1-a*a)*x*x/4)
    area = (1-a*a)*k*k/4
    return n, remainder, area, largest


def strip(k, cutoff, mesh):
    s = 0.0
    for j in range(int(cutoff / mesh)):
        q = (j + .5)*mesh
        transverse = math.sqrt(abs(k*k-q*q))
        if q < k:
            h = transverse/math.tan(transverse)
            count = math.floor(transverse/math.pi)
        else:
            h = transverse/math.tanh(transverse) if transverse else 1
            count = 0
        a = h/k
        s += mesh*(count + .5 - (math.atan(a) + 1/math.hypot(1,a))/math.pi)
    return s-k*k/4


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--scan", action="store_true")
    args = parser.parse_args()
    k0 = 5.135622301840683 + .05**3
    for cutoff in (12, 24, 40):
        n, leftover, area, _ = annulus(k0, .05/k0, cutoff, 500)
        print("benchmark", cutoff, n, leftover, area, "partial excess", n+leftover-area)
    if args.scan:
        for a in (0, .01, .05, .2, .45, .8, .95):
            _, _, _, largest = annulus(40, a, 55, 990, track=True)
            print("radius ratio", a, "largest sampled partial excess", largest)
        for k in (.1, 1, 2, 3.1415, 4.5, 6, 10, 14, 20):
            print("strip", k, "truncated integral minus budget", strip(k, 20*k+15, .004))
