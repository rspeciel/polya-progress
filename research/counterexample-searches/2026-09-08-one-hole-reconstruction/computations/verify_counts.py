#!/usr/bin/env python3
"""Independently check stored floating-count analysis, without importing the solver.

This checks arithmetic and coverage of the stored arrays. It does not certify
eigenvalue completeness, continuum counts, phase integration, or Pólya.
Run after analyze.py; optionally pass --save to retain verify_counts.json.
"""
import argparse
from fractions import Fraction
import json
from pathlib import Path

import numpy as np


HERE = Path(__file__).resolve().parent
AREA = float(Fraction(139657, 40000))
FREE_AREA = 3.5
FLOAT_ATOL = 2e-12
FLOAT_RTOL = 2e-13
ORDER_TOLERANCE = 1e-7


def require(condition, message):
    if not condition:
        raise AssertionError(message)


def close(actual, expected, label):
    require(bool(np.isclose(actual, expected, atol=FLOAT_ATOL,
                            rtol=FLOAT_RTOL)),
            f"{label}: observed {actual!r}, expected {expected!r}")


def verify_run(path, report):
    label = path.stem
    metadata = json.loads(path.with_suffix('.json').read_text())
    with np.load(path, allow_pickle=False) as archive:
        spectrum = archive['eigenvalues'].copy()
        free = archive['free_eigenvalues'].copy()
        phases = archive['phases'].copy()
        residuals = archive['residuals'].copy()
        orthogonality = archive['mass_orthogonality'].copy()
    g, n, k = metadata['g'], metadata['n'], metadata['k']
    emax = metadata['emax']
    points = g * g
    require(spectrum.shape == free.shape == (points, k), label + ': shape')
    require(phases.shape == (points, 2), label + ': phase shape')
    require(bool(np.isfinite(spectrum).all() and np.isfinite(free).all()),
            label + ': nonfinite eigenvalue')
    require(bool((np.diff(spectrum, axis=1) >= 0).all()),
            label + ': unsorted Ritz spectrum')
    require(bool((np.diff(free, axis=1) >= 0).all()),
            label + ': unsorted free spectrum')
    require(Fraction(metadata['area']) == Fraction(139657, 40000),
            label + ': area')
    require(report['spatial_resolution'] == n and report['phase_grid'] == g,
            label + ': report parameters')
    close(report['offset'], metadata['offset'], label + ': phase offset')

    guards = (spectrum > emax).sum(axis=1)
    free_guards = (free > emax).sum(axis=1)
    require(int(guards.min()) >= 5, label + ': insufficient stored guards')
    require(int(free_guards.min()) >= 1, label + ': truncated free window')
    require(int(guards.min()) == metadata['minimum_guard_count'],
            label + ': guard metadata')
    close(float(spectrum[:, -1].min()), metadata['smallest_last_eigenvalue'],
          label + ': last eigenvalue metadata')
    minimum_free_gap = float((spectrum - free).min())
    require(minimum_free_gap >= -ORDER_TOLERANCE,
            label + ': stored Ritz/free ordering discrepancy')

    # Exact duplicates alone are merged. No proximity clustering is used.
    energies, multiplicities = np.unique(spectrum, return_counts=True)
    cumulative = np.cumsum(multiplicities)
    valid = (energies > 0) & (energies <= emax)
    jump_energies = energies[valid]
    jump_counts = cumulative[valid] / points
    require(len(jump_energies) > 0, label + ': empty search window')
    budgets = AREA * jump_energies / (4 * np.pi)
    ratios = jump_counts / budgets
    discrepancies = jump_counts - budgets
    best_index = int(ratios.argmax())
    close(report['best']['E'], float(jump_energies[best_index]),
          label + ': all-jump maximizing energy')
    close(report['best']['ratio'], float(ratios[best_index]),
          label + ': all-jump maximum ratio')
    close(report['best']['count'], float(jump_counts[best_index]),
          label + ': all-jump maximizing count')

    require(emax >= 1, label + ': E >= 1 diagnostic outside window')
    restricted = discrepancies[jump_energies >= 1]
    endpoint_D = int(np.count_nonzero(spectrum <= 1)) / points - AREA / (4 * np.pi)
    max_D = max(endpoint_D, float(restricted.max()) if len(restricted) else -np.inf)
    close(report['best_D_for_E_ge_1']['D'], max_D,
          label + ': maximum D including E=1')

    decomposition_error = 0.0
    objective_fields = ('best', 'best_D_for_E_ge_1', 'at_legacy_energy',
                        'at_98', 'at_120')
    for field in objective_fields:
        row = report[field]
        E = row['E']
        N = int(np.count_nonzero(spectrum <= E)) / points
        N0 = int(np.count_nonzero(free <= E)) / points
        budget = AREA * E / (4 * np.pi)
        expected = {
            'count': N, 'budget': budget, 'ratio': N / budget,
            'D': N - budget, 'exact_free_sample_count': N0,
            'free_grid_error': N0 - FREE_AREA * E / (4 * np.pi),
            'hole_plus_Ritz_loss': N0 - N,
            'area_saving': (FREE_AREA - AREA) * E / (4 * np.pi),
        }
        for key, value in expected.items():
            close(row[key], value, f'{label}: {field}.{key}')
        reconstructed_D = (row['free_grid_error'] - row['hole_plus_Ritz_loss']
                           + row['area_saving'])
        decomposition_error = max(decomposition_error,
                                  abs(reconstructed_D - row['D']))
        close(reconstructed_D, row['D'], label + ': decomposition identity')

    # Independently maximize the physical norm at the four box corners.
    h = 7 / 4
    corners = [(np.pi * i / g, np.pi * j / g)
               for i in (-1, 1) for j in (-1, 1)]
    rho = max(np.hypot(u / 2, (v - u / 2) / h) for u, v in corners)
    box = report['phase_box_diagnostic_at_98']
    close(box['rho'], rho, label + ': phase-box radius')
    require(bool((spectrum >= 0).all()), label + ': negative stored Ritz value')
    shifted = (np.sqrt(spectrum) + rho) ** 2
    box_count = int(np.count_nonzero(shifted < 98)) / points
    close(box['lower_count'], box_count, label + ': strict phase-box count')
    close(box['D'], box_count - AREA * 98 / (4 * np.pi),
          label + ': phase-box discrepancy')
    require(box['certified'] is False, label + ': unsupported certification flag')

    if metadata['offset'] == 0:
        supercell = report['supercell_at_98']
        K_L = int(np.count_nonzero(spectrum < 98))
        boundary_loss = 8 * n * g - 1
        area_budget = points * AREA * 98 / (4 * np.pi)
        expected = {
            'L': g, 'outer_dimension_cost': boundary_loss, 'K_L': K_L,
            'surviving_dimension_lower_bound': K_L - boundary_loss,
            'required_area_budget': area_budget,
            'margin': K_L - boundary_loss - area_budget,
        }
        for key, value in expected.items():
            close(supercell[key], value, f'{label}: supercell.{key}')
        require(supercell['certified'] is False,
                label + ': unsupported supercell certification flag')
    else:
        require('supercell_at_98' not in report,
                label + ': shifted grid used as origin supercell')

    return {
        'label': label, 'status': 'passed stored-array arithmetic checks',
        'phase_points': points, 'stored_values_per_phase': k,
        'raw_distinct_jumps_in_window': len(jump_energies),
        'all_jump_maximum_ratio': float(ratios[best_index]),
        'all_jump_maximizing_energy': float(jump_energies[best_index]),
        'maximum_D_for_E_ge_1': max_D, 'D_at_E_1': endpoint_D,
        'minimum_stored_Ritz_guard_count': int(guards.min()),
        'minimum_stored_free_guard_count': int(free_guards.min()),
        'minimum_stored_Ritz_minus_free': minimum_free_gap,
        'maximum_decomposition_roundoff': decomposition_error,
        'nearest_stored_Ritz_distance_to_98': float(abs(spectrum - 98).min()),
        'nearest_shifted_value_distance_to_98': float(abs(shifted - 98).min()),
        'maximum_stored_relative_residual': float(residuals.max()),
        'maximum_stored_mass_orthogonality_error': float(orthogonality.max()),
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--save', action='store_true',
                        help='also write this directory\'s verify_counts.json')
    args = parser.parse_args()
    reports = json.loads((HERE / 'analysis.json').read_text())
    indexed = {row['label']: row for row in reports}
    require(len(indexed) == len(reports), 'duplicate analysis labels')
    paths = sorted(path for path in (HERE / 'data').glob('n*_g*.npz')
                   if not path.stem.endswith('_jumps'))
    require(set(indexed) == {path.stem for path in paths},
            'analysis.json and completed archives differ; rerun analyze.py first')
    output = {
        'status': 'floating-point stored-count audit; no spectral certification',
        'method': 'independent array arithmetic; solver.py and analyze.py are not imported',
        'limits': ['does not prove that the eigensolver found every low mode',
                   'does not enclose eigenvalues or phase integration error',
                   'does not certify a continuum exclusion or counterexample'],
        'comparison_tolerances': {'absolute': FLOAT_ATOL, 'relative': FLOAT_RTOL,
                                 'Ritz_free_ordering': ORDER_TOLERANCE},
        'runs': [verify_run(path, indexed[path.stem]) for path in paths],
    }
    text = json.dumps(output, indent=2) + '\n'
    if args.save:
        (HERE / 'verify_counts.json').write_text(text)
    print(text, end='')


if __name__ == '__main__':
    main()
