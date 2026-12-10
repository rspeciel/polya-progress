"""Diagnostic physical Green compression for three equilateral circular holes.

Uses platform libm Bessel values, not interval arithmetic. Outputs are diagnostics,
not a proof of any infinite-dimensional sign or eigenvalue count. The analytic
tail sign stated in RESULT.md is separate from rounded evaluation of entries.
Run with Python 3; no third-party libraries. Writes only charge_probe.json here.
"""
import ctypes
import json
import math
from pathlib import Path

lib = ctypes.CDLL(None)
for name in ("jn", "yn"):
    function = getattr(lib, name)
    function.argtypes = (ctypes.c_int, ctypes.c_double)
    function.restype = ctypes.c_double


def compression(t, radius=0.05, center_radius=0.4, cutoff=16):
    j = lib.jn(0, t * radius)
    diagonal = -j * lib.yn(0, t * radius)
    off_diagonal = -j * j * lib.yn(0, t * math.sqrt(3) * center_radius)
    for n in range(cutoff + 1):
        alpha = lib.yn(n, t) / lib.jn(n, t) * lib.jn(n, t * center_radius) ** 2
        multiplicity = 1 if n == 0 else 2
        diagonal += j * j * multiplicity * alpha
        off_diagonal += j * j * multiplicity * alpha * math.cos(2 * math.pi * n / 3)
    return {
        "four_times_diagonal": diagonal,
        "four_times_off_diagonal": off_diagonal,
        "four_times_full_eigenvalues": [diagonal + 2 * off_diagonal,
                                         diagonal - off_diagonal,
                                         diagonal - off_diagonal],
        "four_times_pair_eigenvalues": [diagonal + off_diagonal,
                                         diagonal - off_diagonal],
    }


candidates = []
for i in range(1, 14000):
    t = 2.405 + i / 10000
    result = compression(t)
    if min(result["four_times_pair_eigenvalues"]) > 0.02 and result["four_times_full_eigenvalues"][0] < -0.02:
        candidates.append((t, result))

if not candidates:
    raise RuntimeError("No diagnostic candidate found in the prescribed scan")
t, _ = candidates[len(candidates) // 2]
report = {
    "status": "floating diagnostic; not a spectral certificate",
    "geometry": {"hole_radius": 0.05, "center_radius": 0.4,
                 "center_angles": [0, 2 * math.pi / 3, 4 * math.pi / 3]},
    "frequency": t,
    "energy": t * t,
    "candidate_count": len(candidates),
    "candidate_frequency_range": [candidates[0][0], candidates[-1][0]],
    "cutoff_checks": {str(n): compression(t, cutoff=n) for n in (6, 12, 16, 24)},
    "limits": ["Positive pair compressions do not prove positive full pair operators.",
               "Negative full compressed direction requires rounded-entry enclosure for certification.",
               "The separate analytic existence theorem proves full-operator phenomena without this scan."],
}
Path(__file__).with_suffix(".json").write_text(json.dumps(report, indent=2) + "\n")
print(json.dumps(report, indent=2))
