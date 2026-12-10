"""Bounded floating diagnostic of physical constant-charge inertia versus area.

All matrix eigenvalues use the exact circulant diagonalization formula. Bessel
values and zero enclosures are ordinary floating-point libm calculations, not
certificates. Output is confined to the neighboring coherence_scaling.json.
"""
import bisect
import ctypes
from fractions import Fraction
import json
import math
from pathlib import Path

lib = ctypes.CDLL(None)
for name in ("jn", "yn"):
    f = getattr(lib, name)
    f.argtypes = (ctypes.c_int, ctypes.c_double)
    f.restype = ctypes.c_double


def disk_roots(maximum):
    roots = []
    for n in range(math.ceil(maximum) + 1):
        x = float(n) if n else 0.0
        fx = lib.jn(n, x)
        while x < maximum:
            y = min(x + 0.2, maximum)
            fy = lib.jn(n, y)
            if fx * fy < 0:
                lo, hi = x, y
                flo = fx
                for _ in range(50):
                    mid = (lo + hi) / 2
                    fm = lib.jn(n, mid)
                    if flo * fm <= 0:
                        hi = mid
                    else:
                        lo, flo = mid, fm
                root = (lo + hi) / 2
                roots.extend([root] * (1 if n == 0 else 2))
            x, fx = y, fy
    return sorted(roots)


MAXIMUM = 129.0
ROOTS = disk_roots(MAXIMUM)
COSINES = {}


def disk_count(t):
    return bisect.bisect_right(ROOTS, t)


def spectral_distance(t):
    j = bisect.bisect_left(ROOTS, t)
    candidates = ROOTS[max(0, j-1):min(len(ROOTS), j+1)]
    return min(abs(t*t - s*s) for s in candidates)


def matrix_eigenvalues(m, r, R, t, extra=6):
    if m not in COSINES:
        COSINES[m] = [[math.cos(2*math.pi*ell*s/m) for s in range(m)]
                      for ell in range(m)]
    j = lib.jn(0, t*r)
    row = [-j * lib.yn(0, t*r)] + [
        -j*j * lib.yn(0, 2*t*R*math.sin(math.pi*s/m)) for s in range(1, m)]
    eigenvalues = [sum(value * factor for value, factor in zip(row, cosines))
                   for cosines in COSINES[m]]
    cutoff = math.ceil(t) + extra
    for n in range(cutoff + 1):
        alpha = lib.yn(n, t) / lib.jn(n, t) * lib.jn(n, t*R)**2
        eigenvalues[n % m] += m*j*j*alpha
        if n:
            eigenvalues[-n % m] += m*j*j*alpha
    return eigenvalues, cutoff


def evaluate(m, r_fraction, R_fraction, t_fraction, extra=6):
    r, R, t = map(float, (r_fraction, R_fraction, t_fraction))
    if not (r < R*math.sin(math.pi/m) and R+r < 1):
        return None
    w = (1-m*r_fraction*r_fraction)*t_fraction*t_fraction/4
    floor_w = w.numerator // w.denominator
    outer, per_hole = disk_count(t), disk_count(t*r)
    target = max(0, outer-m*per_hole-floor_w)
    eig, cutoff = matrix_eigenvalues(m, r, R, t, extra)
    a = sum(eig)/m
    trace_square = sum(e*e for e in eig)
    raw = (m*a)**2/trace_square if a < 0 else None
    coherence = math.ceil(raw) if raw is not None else None
    return {
        "m": m, "r": str(r_fraction), "R": str(R_fraction),
        "t": str(t_fraction), "energy": t*t,
        "area_budget_exact": str(w), "area_budget": float(w),
        "area_budget_floor": floor_w, "integer_area_budget": w.denominator == 1,
        "outer_disk_count": outer, "each_hole_count": per_hole,
        "all_hole_count": m*per_hole, "required_index_weak": target,
        "required_index_strict": max(0, outer-m*per_hole-(math.ceil(w)-1)),
        "disk_energy_distance": spectral_distance(t),
        "hole_energy_distance": spectral_distance(t*r),
        "outer_cutoff": cutoff, "four_times_diagonal": a,
        "negative_compressed_eigenvalues": sum(e < 0 for e in eig),
        "minimum_absolute_four_times_eigenvalue": min(abs(e) for e in eig),
        "coherence_raw_bound": raw, "coherence_integer_bound": coherence,
        "coherence_S": trace_square/(a*a)-m if a < 0 else None,
        "four_times_eigenvalues": eig,
    }


records = []
for m in (3,4,6,8,12,16,24,32,48,64):
    for beta in (Fraction(3,5),Fraction(1),Fraction(7,5),Fraction(8,5),Fraction(7,4)):
        for R in (Fraction(11,20),Fraction(13,20),Fraction(3,4)):
            for ai in range(15,41):
                alpha = Fraction(ai,20)
                result = evaluate(m,beta/m,R,alpha*m)
                if result is not None:
                    records.append(result)

usable = [r for r in records if r["required_index_weak"] >= 2
          and r["four_times_diagonal"] < 0
          and r["disk_energy_distance"] > 0.25
          and r["hole_energy_distance"] > 0.01]
success = [r for r in usable if r["negative_compressed_eigenvalues"] >= r["required_index_weak"]]
coherence_failure = [r for r in success if r["coherence_integer_bound"] < r["required_index_weak"]]
coherence_failure.sort(key=lambda r:(r["required_index_weak"]-r["coherence_integer_bound"],r["m"]),reverse=True)

selected = coherence_failure[:8]
three = evaluate(3,Fraction(9,25),Fraction(12,25),Fraction(13,2))
selected.append(three)
family = []
for m in (6,8,12,16,24,32,48,64):
    family.append(evaluate(m,Fraction(8,5)/m,Fraction(13,20),Fraction(13,10)*m))

crosschecks=[]
for row in selected+family:
    if row is None:
        continue
    repeat = evaluate(row["m"],Fraction(row["r"]),Fraction(row["R"]),Fraction(row["t"]),extra=18)
    crosschecks.append({"m":row["m"],"r":row["r"],"R":row["R"],"t":row["t"],
      "maximum_eigenvalue_change":max(abs(a-b) for a,b in zip(row["four_times_eigenvalues"],repeat["four_times_eigenvalues"])),
      "negative_count_repeat":repeat["negative_compressed_eigenvalues"],
      "coherence_bound_repeat":repeat["coherence_integer_bound"]})

report={
    "status":"floating diagnostic, not certified spectral counts or matrix entries",
    "scan":{"hole_counts":[3,4,6,8,12,16,24,32,48,64],"beta":["3/5","1","7/5","8/5","7/4"],
            "center_radii":["11/20","13/20","3/4"],"alpha_i_over_20":[15,40],
            "r_rule":"beta/m","t_rule":"alpha*m","admissible_records":len(records)},
    "disk_root_generation":{"maximum_frequency":MAXIMUM,"root_step":0.2,"bisections":50,
                            "count_with_multiplicity":len(ROOTS)},
    "screen_counts":{"negative_diagonal_residual_target_at_least_2":len(usable),
                     "compressed_inertia_meets_target":len(success),
                     "coherence_fails_but_compressed_inertia_meets_target":len(coherence_failure)},
    "selected_cases":selected,"growing_family":family,"cutoff_crosschecks":crosschecks,
    "all_records":records,
    "limits":["Floats do not certify zero locations or inertia.",
               "A compression lower-bounds full negative index, never upper-bounds it.",
               "Hole counts are subtracted in the exact target.",
               "One-sided outer tail sign makes a rigorously enclosed truncated negative subspace sufficient.",
               "The scan is finite and supplies no asymptotic scaling theorem."]}
Path(__file__).with_suffix(".json").write_text(json.dumps(report,indent=2)+"\n")
print(json.dumps({k:v for k,v in report.items() if k!="all_records"},indent=2))
