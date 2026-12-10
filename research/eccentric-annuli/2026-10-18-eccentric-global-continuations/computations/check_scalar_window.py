"""Exact-rational replay of the previously recorded all-energy obstruction.

This checks the global-reduction manuscript's Target (W), including its
half-open [mu,k) convention. It is not a domain counterexample.

Use the unchanged companion's rational interval Bessel engine. Put
K_m=(pi/2)Y_m-gamma*J_m, so R_m=K_m/J_m=(pi/2)q_m-gamma.
This increasing affine change preserves every threshold comparison.

The finite permutation sigma=(0,2,3,4,5,1) satisfies
R_sigma(m)(k)>R_m(mu) for m=0,...,5, and fixes |m|>=6.
For m>=4, k^2/[4(m+1)]<1 makes J_m positive throughout (0,k].
The radial Wronskian therefore completes the strict comparison for all
omitted orders. Adjacent-order Wronskians make R_m decrease with m.
Both endpoint sequences are below threshold 1 through m=6, hence at
every order. Disk counts are 3 and 1 by adjacent-order zero interlacing.

For every real threshold the permutation injects the inner strict
superlevel set into the outer one. Thus the strict-below scalar count
difference is at least 3-1=2, including endpoint equalities. At threshold
1 both superlevel sets vanish, so the infimum is exactly 2. This is the
source's half-open window count. The area term is 79581/40000<2.

Run with assertions enabled. Requires only Python's standard library;
prints JSON and writes no files. The Wronskian/interlacing steps above
are analytic inputs, distinct from the finite arithmetic replay.
"""
from pathlib import Path
from fractions import Fraction as F
import hashlib
import json
import runpy


def main():
    engine = (Path(__file__).resolve().parents[2]
              / "2026-10-18-eccentric-instability-execution/computations"
              / "eccentric_concentric_certificate.py")
    assert hashlib.sha256(engine.read_bytes()).hexdigest() == (
        "9cb1955551e4c18c505f2e9ad0c063903272c982de6c06b52b56d915c53f726c")
    ns = runpy.run_path(str(engine))
    JK = ns["JK"]
    k, mu = F(77, 20), F(131, 50)
    data = [[JK(m, t) for m in range(7)] for t in (k, mu)]
    ratios = [[K/J for J, K in endpoint] for endpoint in data]
    sigma = [0, 2, 3, 4, 5, 1]
    margins = [ratios[0][image]-ratios[1][m]
               for m, image in enumerate(sigma)]
    assert all(x.lo > 0 for x in margins)
    assert all(x.hi < 1 for endpoint in ratios for x in endpoint)
    assert k*k/20 < 1
    counts = []
    for endpoint in data:
        signs = []
        for J, K in endpoint:
            assert J.lo > 0 or J.hi < 0
            signs.append(1 if J.lo > 0 else -1)
        assert signs[-1] == 1
        radial = [0]*len(signs)
        for m in range(len(signs)-2, -1, -1):
            radial[m] = radial[m+1]+int(signs[m] != signs[m+1])
        counts.append(radial[0]+2*sum(radial[1:]))
    assert counts == [3, 1]
    area = (k*k-mu*mu)/4
    assert area == F(79581, 40000) < 2
    print(json.dumps({
        "date": "2026-10-18",
        "status": "Target (W) is false; no Polya counterexample.",
        "arithmetic": "Fraction interval arithmetic; no floating decisions",
        "window_convention": "[mu,k), including threshold equalities",
        "k": str(k), "mu": str(mu), "r": str(mu/k),
        "disk_counts": counts,
        "permutation_images": sigma,
        "strict_positive_permutation_margin_enclosures":
            [x.display() for x in margins],
        "all_endpoint_transformed_ratios_below_one_through_order": 6,
        "analytic_completion": "Positive J tail and both Wronskian identities",
        "minimum_over_all_real_phases": 2,
        "area_term": str(area), "strict_excess": str(2-area),
        "engine_sha256": hashlib.sha256(engine.read_bytes()).hexdigest(),
    }, indent=2))


if __name__ == "__main__":
    main()
