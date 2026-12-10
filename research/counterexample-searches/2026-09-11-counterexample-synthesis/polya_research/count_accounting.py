"""Reproduce count/area accounting from the retained per-phase Ritz spectra.

All comparisons are floating point.  This is not a phase-coverage or inertia
certificate.  The reciprocal-lattice enumeration is complete for each
reported energy by |q dot e_i| <= sqrt(E).
"""
import argparse
import json
from pathlib import Path
import numpy as np


def summarize(path: Path) -> dict:
    with np.load(path) as z:
        phases = z['phases']
        values = z['ritz_values']
        area = float(z['area'])
        w = float(z['w'])
    ev = np.sort(values[np.isfinite(values)])
    if not len(ev):
        raise ValueError(f'No saved Ritz values in {path}.')
    last = np.r_[np.nonzero(np.diff(ev) != 0)[0], len(ev)-1]
    occupation = (last + 1) / len(phases)
    ratios = 4*np.pi*occupation/(area*ev[last])
    energy = float(ev[last[np.argmax(ratios)]])
    counts = np.sum(values <= energy, axis=1)
    h = np.sqrt(3)/2
    mmax = int(np.ceil((np.sqrt(energy)+np.pi)/(2*np.pi))) + 1
    integers = np.arange(-mmax, mmax+1)
    m1, m2 = np.meshgrid(integers, integers, indexing='ij')
    free_counts = []
    for t1, t2 in phases:
        px = t1 + 2*np.pi*m1
        py = (t2 + 2*np.pi*m2 - px/2)/h
        free_counts.append(np.count_nonzero(px*px + py*py <= energy))
    free_mean = float(np.mean(free_counts))
    free_budget = h*energy/(4*np.pi)
    result = {
        'w': w, 'energy': energy,
        'phase_count_min': int(counts.min()),
        'phase_count_max': int(counts.max()),
        'sampled_free_mean': free_mean,
        'free_area_budget': free_budget,
        'sampled_free_grid_error': free_mean - free_budget,
        'sampled_free_minus_ritz': free_mean - float(counts.mean()),
        'removed_area_budget': (h-area)*energy/(4*np.pi),
        'ritz_surplus': float(counts.mean()) - area*energy/(4*np.pi)
    }
    if values.shape[1] >= 10:
        result.update({
            'sampled_band_9_min': float(np.nanmin(values[:, 8])),
            'sampled_band_9_max': float(np.nanmax(values[:, 8])),
            'sampled_band_10_min': float(np.nanmin(values[:, 9]))
        })
    return result


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('spectra', type=Path, nargs='+')
    args = parser.parse_args()
    print(json.dumps([summarize(p) for p in args.spectra], indent=2))
