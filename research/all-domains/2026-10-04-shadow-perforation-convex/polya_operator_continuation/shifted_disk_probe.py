"""Floating diagnostics for homogenized Bergman traces on expanding disks.

No perforated-domain mesh is computed. Bessel roots and modified-Bessel ratios
are floating point; the analytic existence theorem does not depend on this file.
"""
from pathlib import Path
import json
import math
import numpy as np
from scipy.special import jn_zeros, ive


def i_ratio(n: int, x: float) -> float:
    """I_{n+1}(x)/I_n(x); backward continued fraction avoids underflow."""
    a, b = float(ive(n + 1, x)), float(ive(n, x))
    if b > 0 and math.isfinite(a / b):
        return a / b
    extra = int(max(100, 2 * x))
    r = 0.0
    for m in range(n + extra, n - 1, -1):
        r = x / (2 * (m + 1) + x * r)
    return r


def run(L: float, V: float, ratio: float) -> dict:
    threshold = ratio * V
    maxroot = L * math.sqrt(threshold - V)
    rows = []
    x = L * math.sqrt(V)
    for n in range(int(maxroot) + 1):
        roots = jn_zeros(n, int(maxroot / math.pi) + 5)
        for root in roots[roots < maxroot]:
            lam0 = float((root / L) ** 2)
            lam = lam0 + V
            p_sum = 0.0
            for signed_n in ([0] if n == 0 else [n, -n]):
                m = abs(signed_n + 1)
                boundary = (m + signed_n + 1) / L + math.sqrt(V) * i_ratio(m, x)
                p = V / lam + 2 * lam0 * boundary / (L * lam ** 2)
                assert -1e-12 <= p <= 1 + 1e-12
                p_sum += p
            mult = 1 if n == 0 else 2
            rows.append((lam, mult, p_sum))
    rows.sort()
    k = sum(m for _, m, _ in rows)
    E = rows[-1][0]
    S = sum(lam * m for lam, m, _ in rows)
    B = sum(p for _, _, p in rows)
    cut = sum(4 * p / lam for lam, _, p in rows)
    R = L * L - cut
    return dict(L=L, V=V, external_threshold=threshold, last_eigenvalue=E,
                k=k, mean_ratio=S/(k*E), B=B, R=R,
                tail_mass_ratio=E*R/B,
                polya_ratio=L*L*E/(4*k),
                asymptotic_tail_mass_ratio=4/math.log(ratio),
                asymptotic_polya_ratio=ratio/(ratio-1))


if __name__ == '__main__':
    V = math.pi / 2
    results = [run(L, V, ratio) for ratio in (8.0, 16.0)
               for L in (5.0, 10.0, 20.0, 40.0)]
    output = {'status': 'floating diagnostic; homogenized operators, not meshed holes',
              'results': results}
    Path(__file__).with_suffix('.json').write_text(json.dumps(output, indent=2))
    for row in results:
        print('ratio=%g L=%g k=%d tail/B=%.12f t=%.12f' %
              (row['external_threshold']/V, row['L'], row['k'],
               row['tail_mass_ratio'], row['polya_ratio']))
