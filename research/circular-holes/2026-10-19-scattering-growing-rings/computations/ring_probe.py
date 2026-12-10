"""Reproducible floating diagnostics for growing circular necklaces.

No interval certification is claimed. Uses system libm only. Writes exclusively
beside this script. Circle charges have total integral one; saved eigenvalues
are those of four times the upper Green compression. The omitted outer angular
tail is negative semidefinite in exact arithmetic.
"""
import bisect
import ctypes
from fractions import Fraction
import json
import math
from pathlib import Path
import platform
import sys
import time

LIB = ctypes.CDLL(None)
for name in ("jn", "yn"):
    fun = getattr(LIB, name)
    fun.argtypes = (ctypes.c_int, ctypes.c_double)
    fun.restype = ctypes.c_double


def disk_roots(maximum):
    roots = []
    for n in range(math.ceil(maximum) + 1):
        x = float(n) if n else 0.0
        fx = LIB.jn(n, x)
        while x < maximum:
            y = min(x + 0.2, maximum)
            fy = LIB.jn(n, y)
            if fx * fy < 0:
                lo, hi, flo = x, y, fx
                for _ in range(45):
                    mid = (lo + hi) / 2
                    fm = LIB.jn(n, mid)
                    if flo * fm <= 0:
                        hi = mid
                    else:
                        lo, flo = mid, fm
                roots.extend([(lo + hi) / 2] * (1 if n == 0 else 2))
            x, fx = y, fy
    return sorted(roots)


def eigenvalues(m, beta, R, t, extra=6):
    r = float(beta) / m
    J = LIB.jn(0, t * r)
    row = [-J * LIB.yn(0, t * r)] + [
        -J * J * LIB.yn(0, 2 * t * float(R) * math.sin(math.pi * s / m))
        for s in range(1, m)
    ]
    # Real DFT; conjugate sectors agree up to rounding.
    eig = [math.fsum(row[s] * math.cos(2 * math.pi * ell * s / m)
                     for s in range(m)) for ell in range(m)]
    cutoff = math.ceil(t) + extra
    corrections = [0.0] * m
    for n in range(cutoff + 1):
        value = m * J * J * LIB.yn(n, t) / LIB.jn(n, t) * LIB.jn(n, t * float(R)) ** 2
        corrections[n % m] += value
        if n:
            corrections[-n % m] += value
    return [a + b for a, b in zip(eig, corrections)], cutoff, eig, corrections


def record(m, beta, R, frequency, roots, save_spectrum=False):
    t = float(frequency)
    r = beta / m
    assert float(r) < float(R) * math.sin(math.pi / m)
    assert R + r < 1
    w = (1 - m * r * r) * frequency * frequency / 4
    N = bisect.bisect_right(roots, t)
    H = bisect.bisect_right(roots, t * float(r))
    L = max(0, N - m * H - w.numerator // w.denominator)
    e, cutoff, free, reflected = eigenvalues(m, beta, R, t)
    neg = sum(x < 0 for x in e)
    tau = abs(LIB.jn(0, t * float(r)) * LIB.yn(0, t * float(r)))
    score = math.fsum(-2 * tau * x / (x * x + tau * tau) for x in e)
    a = math.fsum(e) / m
    coherence = (m * a) ** 2 / math.fsum(x * x for x in e) if a < 0 else None
    j = bisect.bisect_left(roots, t)
    distance = min(abs(t * t - s * s) for s in roots[max(0, j-1):j+1])
    out = {
        "m": m, "beta": str(beta), "R": str(R), "r": str(r),
        "frequency": str(frequency), "frequency_shift": str(frequency - Fraction(5, 4) * m),
        "area_budget_exact": str(w), "outer_count": N, "per_hole_count": H,
        "target": L, "negative_count": neg, "index_surplus": neg - L,
        "signed_self_score": score, "coherence_raw": coherence,
        "outer_energy_distance": distance, "cutoff": cutoff,
        "minimum_absolute_eigenvalue": min(abs(x) for x in e),
        "maximum_conjugacy_error": max(abs(e[k] - e[-k % m]) for k in range(m)),
        "positive_sectors": [k for k, x in enumerate(e) if x >= 0],
    }
    if save_spectrum:
        repeat, _, _, _ = eigenvalues(m, beta, R, t, extra=18)
        out.update({
            "four_times_eigenvalues": e, "free_eigenvalues": free,
            "outer_correction_eigenvalues": reflected,
            "repeat_cutoff": math.ceil(t) + 18,
            "maximum_cutoff_change": max(abs(x-y) for x, y in zip(e, repeat)),
            "repeat_negative_count": sum(x < 0 for x in repeat),
        })
    return out


def main():
    begin = time.monotonic()
    ms = [8, 12, 16, 24, 32, 48, 64, 96, 128, 192, 256, 384, 512]
    maximum = 642.0
    roots = disk_roots(maximum)
    print("Root calculation complete:", len(roots), "with multiplicity", flush=True)
    beta, R = Fraction(7, 4), Fraction(13, 20)
    baseline = [record(m, beta, R, Fraction(5, 4) * m, roots, True) for m in ms]
    for rec in baseline:
        print({k: rec[k] for k in ("m", "target", "negative_count", "signed_self_score",
                                  "outer_energy_distance", "maximum_cutoff_change")}, flush=True)
    scan = []
    for m in [32, 64, 128, 256, 512]:
        for q in range(-20, 21):
            scan.append(record(m, beta, R, Fraction(5, 4) * m + Fraction(q, 40), roots))
        print("Frequency window completed:", m, flush=True)
    summaries = []
    for m in [32, 64, 128, 256, 512]:
        rows = [row for row in scan if row["m"] == m]
        summaries.append({
            "m": m, "samples": len(rows),
            "minimum_negative_fraction": min(row["negative_count"] / m for row in rows),
            "maximum_target_fraction": max(row["target"] / m for row in rows),
            "minimum_index_surplus": min(row["index_surplus"] for row in rows),
            "compression_failures": sum(row["index_surplus"] < 0 for row in rows),
            "signed_score_failures": sum(row["signed_self_score"] <= row["target"]-1 for row in rows),
            "minimum_outer_energy_distance": min(row["outer_energy_distance"] for row in rows),
        })
    result = {
        "status": "ordinary floating diagnostics, not certified counts, matrix entries, or uniform theorem",
        "python": sys.version, "platform": platform.platform(),
        "root_specification": {"maximum": maximum, "step": 0.2, "bisections": 45,
                               "roots_with_multiplicity": len(roots)},
        "baseline": baseline, "frequency_windows": scan, "window_summaries": summaries,
        "elapsed_seconds": time.monotonic() - begin,
        "limits": [
            "The growing family changes geometry with m; fixed-domain Weyl asymptotics are insufficient.",
            "Only a compression is evaluated; insufficient compressed inertia never refutes the domain.",
            "Cutoff agreement and conjugacy agreement do not enclose numerical rounding error.",
            "No outer-pole distances were screened out of the saved frequency windows.",
        ],
    }
    Path(__file__).with_suffix(".json").write_text(json.dumps(result, indent=2) + "\n")
    print(json.dumps(summaries, indent=2))
    print("Elapsed", result["elapsed_seconds"], flush=True)


if __name__ == "__main__":
    main()
