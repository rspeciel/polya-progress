#!/usr/bin/env python3
"""Independently verify the saved exact disk-screen certificate.

Default operation reads the certificate and source files, reconstructs every
saved Bessel sign, and prints a small JSON summary. It writes no files unless
--output is supplied. No floating-point arithmetic or Bessel library is used.

For E=p/q>0, S_l(E)=sum_{j>=0}(-E/4)^j*l!/[j!*(l+j)!].
Unlike screen_certificate.py, this checker forms integer numerators over the
common positive denominator

    D_N=(4q)^N N! (l+N)! / l!,  N=96.

Starting with T_N=(-p)^N, it generates each numerator term backward using
T_{j-1}=-T_j*(4q)*j*(l+j)/p, checking every integer division. If U_N is their
sum, the numerator of S_{N+1} over D_{N+1} is

    U_N*(4q)*(N+1)*(l+N+1)+(-p)^(N+1).

The next term ratio is p/[(4q)*(N+1)*(l+N+1)]<1, and later ratios decrease.
Thus strictly matching signs of these two numerators certify the Bessel sign.
N=96 means 96 recurrence steps beyond the constant: the two partial sums have
97 and 98 terms, respectively.

Analytic interpretation of the checked signs: normalized Bessel functions have
no zeros on 0<x<=1 (their first two series terms sum to at least 3/4 and the
remaining paired tail is nonnegative). For l>=1, applying interval Poincare to
y=sqrt(x)J_l(x) gives spacing >=pi between consecutive positive zeros. For l=0
and x>=1 the same argument gives spacing >=2*pi/sqrt(5)>2. Every later sampling
interval has length <=1; all sampled values have certified nonzero signs, and
positive zeros are simple. Sign changes therefore count every radial zero.
The omitted angular orders have l*l>E by the checked cutoff. Multiplicities
are one at l=0 and two otherwise. This checker verifies the finite disk-count
ingredient; the domain comparison and amplitude minimization are established
in RESULT.md and documented in screen_certificate.py.
"""

from __future__ import annotations

import argparse
from fractions import Fraction
from functools import lru_cache
import hashlib
import json
from math import isqrt
from pathlib import Path


TRUNCATION_INDEX = 96


@lru_cache(maxsize=None)
def independent_sign(order: int, energy: Fraction) -> int:
    """Strict sign from independently reconstructed integer numerators."""
    assert order >= 0 and energy > 0
    p, q = energy.numerator, energy.denominator
    N = TRUNCATION_INDEX
    term = (-p)**N
    total = term
    for j in range(N, 0, -1):
        product = -term*(4*q)*j*(order+j)
        assert product % p == 0, (order, str(energy), j)
        term = product//p
        total += term
    denominator_ratio = 4*q*(N+1)*(order+N+1)
    assert 0 < p < denominator_ratio
    next_total = total*denominator_ratio+(-p)**(N+1)
    assert total*next_total > 0, (order, str(energy))
    return 1 if total > 0 else -1


def verify(certificate_path: Path, source_path: Path) -> dict:
    independent_sign.cache_clear()
    certificate_bytes = certificate_path.read_bytes()
    data = json.loads(certificate_bytes)
    source_hash = hashlib.sha256(source_path.read_bytes()).hexdigest()
    assert data['certificate_script_sha256'] == source_hash
    assert data['minimum_frequency'] == 24
    assert data['certified_contiguous_ranks'] == [1, 139]
    assert Fraction(data['C_24_exact']) == Fraction(1300, 1377)
    assert data['all_exact_checks_passed'] is True
    cases = data['cases']
    assert len(cases) == 140
    sign_entries_checked = 0
    for rank, case in enumerate(cases, 1):
        assert case['rank'] == rank
        energy = Fraction(case['energy_exact'])
        assert energy == Fraction(1377*rank, 325)
        assert energy > 1
        root_floor = isqrt(energy.numerator//energy.denominator)
        omitted_start = root_floor+1
        assert root_floor**2 <= energy < omitted_start**2
        assert case['omitted_orders_start'] == omitted_start
        assert case['angular_orders_included'] == list(range(omitted_start))
        assert Fraction(case['omitted_orders_energy_lower_bound_exact']) == omitted_start**2

        # The list stores squared radii, including the normalized initial sign.
        samples = [Fraction(value) for value in case['sample_squared_radii_exact']]
        expected_samples = [Fraction(j*j) for j in range(omitted_start)]
        if expected_samples[-1] != energy:
            expected_samples.append(energy)
        assert samples == expected_samples
        assert samples[0] == 0 and samples[1] == 1 and samples[-1] == energy
        assert all(left < right for left, right in zip(samples, samples[1:]))
        # Grid structure proves all intervals in the radius variable are <=1.
        assert samples[-1] < omitted_start**2

        rows = case['normalized_bessel_sign_rows']
        assert len(rows) == omitted_start
        for order, row in enumerate(rows):
            reconstructed = [1]+[independent_sign(order, point) for point in samples[1:]]
            assert row == reconstructed, (rank, order)
            assert all(value in (-1, 1) for value in reconstructed)
            sign_entries_checked += len(samples)-1
        assert case['all_endpoint_signs_nonzero'] is True
        assert case['both_truncations_agree'] is True
        radial_counts = [sum(left != right for left, right in zip(row, row[1:]))
                         for row in rows]
        assert radial_counts == case['radial_counts']
        disk_count = radial_counts[0]+2*sum(radial_counts[1:])
        assert disk_count == case['disk_count']
        strict_exclusion = disk_count < rank
        assert case['origin_disk_screen_proves_strict_exclusion'] == strict_exclusion
        assert strict_exclusion == (rank <= 139)
    assert cases[-1]['disk_count'] == 140
    assert data['first_failure_of_this_screen']['rank'] == 140
    assert data['first_failure_of_this_screen']['disk_count_at_screen_threshold'] == 140
    cache = independent_sign.cache_info()
    return {
        'status': 'all independent exact integer checks passed',
        'arithmetic': 'integer common-denominator numerators; exact rational input parsing',
        'bessel_truncation_index': TRUNCATION_INDEX,
        'consecutive_partial_sum_term_counts': [TRUNCATION_INDEX+1, TRUNCATION_INDEX+2],
        'ranks_checked': len(cases),
        'certified_contiguous_ranks': [1, 139],
        'unique_sign_enclosures_reconstructed': cache.misses,
        'saved_sign_entries_checked': sign_entries_checked,
        'all_saved_signs_reproduced': True,
        'all_integer_divisions_exact': True,
        'all_sample_grids_and_angular_cutoffs_checked': True,
        'all_endpoints_certifiably_nonzero': True,
        'all_multiplicity_counts_checked': True,
        'rank_140_disk_count': cases[-1]['disk_count'],
        'scope': 'Independently verifies the complete finite disk-count certificate; the continuum theorem also uses the documented analytic reduction.',
        'certificate_sha256': hashlib.sha256(certificate_bytes).hexdigest(),
        'certificate_source_sha256': source_hash,
        'independent_checker_sha256': hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
    }


if __name__ == '__main__':
    here = Path(__file__).resolve().parent
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument('--certificate', type=Path,
                        default=here/'data'/'screen_certificate.json')
    parser.add_argument('--source', type=Path, default=here/'screen_certificate.py')
    parser.add_argument('--output', type=Path,
                        help='Optional JSON summary destination; omitted means no file writes.')
    args = parser.parse_args()
    result = verify(args.certificate, args.source)
    payload = json.dumps(result, indent=2)+'\n'
    if args.output is not None:
        args.output.write_text(payload)
    print(payload, end='')
