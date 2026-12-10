#!/usr/bin/env python3
"""Floating diagnostic of the total continuous Bessel phase and its derivative.

Angular unwrapping, special-function evaluations and tails are uncertified.
The purpose is to test whether separate cube-root absolute bounds discard
a useful cancellation before investing in another analytic argument.
"""
from pathlib import Path
import json
import math
import numpy as np
from scipy.special import jv, yv


def phase_shift(t):
    guard = math.ceil(t + 20*t**(1/3) + 50)
    orders = np.arange(guard + 1)
    first, second = jv(orders, t), yv(orders, t)
    raw = np.arctan2(second, first)
    raw = np.where(np.isfinite(raw), raw, -np.pi/2)
    phase = np.unwrap(raw[::-1])[::-1]
    assert abs(phase[-1] + np.pi/2) < 0.001
    assert np.max(np.abs(np.diff(phase))) < 0.6*np.pi
    b = phase / np.pi + 0.5
    B = 2*np.sum(b, dtype=np.longdouble)-b[0]
    with np.errstate(over='ignore', invalid='ignore', divide='ignore'):
        density = 1 / np.hypot(first, second)**2
    density = np.nan_to_num(density)
    derivative = 2/(np.pi**2*t)*(2*np.sum(density)-density[0])
    return {'t': t, 'guard': guard,
            'B_minus_area_minus_half_t': float(B-t*t/4-t/2),
            'B_prime_minus_half_t_minus_half': float(derivative-t/2-0.5)}


if __name__ == '__main__':
    rows = [phase_shift(t) for t in [10., 30., 100., 300., 1000., 3000.,
                                   10000., 30000., 100000.]]
    receipt = {'status': 'uncertified floating diagnostic, not a theorem', 'rows': rows}
    Path(__file__).with_suffix('.json').write_text(json.dumps(receipt, indent=2)+'\n')
    for row in rows:
        print(row)
