"""Merge disjoint closed-cell reflection certificates and audit exact coverage.

The three input CSVs contain exactly the indicated disjoint index ranges.
The [20,300] shard was preserved from the completed prefix of the original
run; the other two shards were run independently. No source CSV is modified.

This independent bookkeeping audit checks the saved rational lower bound
against the desired linear target, rather than trusting the progress logs.
It does not replace the interval arithmetic that produced each row.
"""

import argparse
import csv
from fractions import Fraction as F
from hashlib import sha256
from pathlib import Path

ROOT = Path(__file__).resolve().parent
HEADER = ['cell_index', 'cell_denominator', 'q_lower_scaled',
          'q_scale', 'worst_even_shift']
SOURCES = [
    ('weighted_reflection_cells_20_300.csv', 20, 300),
    ('weighted_reflection_cells_300_400.csv', 300, 400),
    ('weighted_reflection_cells_400_500.csv', 400, 500),
]
OUT = ROOT / 'weighted_reflection_cells_complete.csv'


def read_prefix(name, left, right):
    rows = []
    with (ROOT / name).open(newline='') as f:
        reader = csv.reader(f)
        assert next(reader) == HEADER, (name, 'header')
        for expected in range(left * 64, right * 64):
            raw = next(reader, None)
            assert raw is not None, (name, expected, 'missing cells')
            assert len(raw) == 5, (name, expected, 'incomplete row')
            row = tuple(map(int, raw))
            n, den, lower, scale, shift = row
            assert n == expected, (name, n, expected)
            assert den == 64 and scale == 2**20, (name, n, den, scale)
            assert shift == -1 or (shift > 0 and shift % 2 == 0)
            assert F(lower, scale) > F(27, 20) * F(n + 1, den) - 5
            rows.append(row)
        # All preserved shards have exact endpoints; reject extra rows.
        assert next(reader, None) is None, (name, 'extra shard row')
    return rows


def main(final_only=False):
    if final_only:
        rows = read_prefix(OUT.name, 20, 500)
        print(f'PASS {OUT.name}: {len(rows)} cells [20,500]')
    else:
        for name, _, _ in SOURCES[1:]:
            log = ROOT / name.replace('_cells_', '_certificate_').replace('.csv', '.txt')
            text = log.read_text()
            assert 'PASS 6400 closed midpoint cells' in text, log
        rows = []
        for name, left, right in SOURCES:
            part = read_prefix(name, left, right)
            assert len(part) == (right-left)*64
            rows.extend(part)
            print(f'PASS {name}: {len(part)} cells [{left},{right}]')
    assert len(rows) == 30720
    assert [r[0] for r in rows] == list(range(1280, 32000))
    margins = [F(r[2], r[3]) - F(27, 20)*F(r[0]+1, r[1])+5 for r in rows]
    least = min(margins)
    where = margins.index(least)
    assert least > 0
    if not final_only:
        with OUT.open('w', newline='') as out:
            writer = csv.writer(out)
            writer.writerow(HEADER)
            writer.writerows(rows)
    print('PASS all 30,720 closed cells cover [20,500], with exact consecutive indices.')
    print('PASS every saved lower bound exceeds (27/20)t-5 throughout its closed cell.')
    print(f'Least margin after rounding down: {least.numerator}/{least.denominator}; '
          f'cell [{rows[where][0]}/64,{rows[where][0]+1}/64].')
    print(f'Merged CSV: {OUT.name}; SHA256 {sha256(OUT.read_bytes()).hexdigest()}')
    for name in ('weighted_reflection_certificate.py', 'weighted_reflection_proof.tex',
                 'weighted_phase_quantize.c', 'root_bprime_verify.c',
                 'weighted_p4_factorization.py'):
        path = ROOT / name
        if path.exists():
            print(f'SHA256 {name} {sha256(path.read_bytes()).hexdigest()}')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--final-only', action='store_true',
                        help='Audit the completed CSV directly; no shards or logs needed.')
    main(parser.parse_args().final_only)
