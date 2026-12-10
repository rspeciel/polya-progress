#!/usr/bin/env python3
"""Independent full special-function/arithmetic replay of the rank-64 cover.

No producer module is imported.  The analytic interface, monotonicity,
Sturm completeness, angular-tail and radial arguments are separate inputs.
"""
import bisect
import hashlib
import json
import time
from fractions import Fraction as F
from pathlib import Path
from flint import arb, ctx

ctx.prec = 256
HERE = Path(__file__).resolve().parent
RESEARCH = HERE.parents[1]
SOURCE = RESEARCH / '2026-10-15-eccentric-phase-global/computations'
RECEIPT = SOURCE / 'global_ranks_certificate.json'
ROOTS = RESEARCH / '2026-10-14-eccentric-annuli-baseline/computations/certified_disk_screen_wide.json'


def ball(q):
    q = F(q)
    return arb(q.numerator) / q.denominator


def sign(v):
    if v > 0:
        return 1
    if v < 0:
        return -1
    raise AssertionError(('unresolved Arb sign', str(v)))


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def run():
    started = time.time()
    data = json.loads(RECEIPT.read_text())
    roots_data = json.loads(ROOTS.read_text())
    assert data['complete'] is True and data['pending_cells'] == []
    assert data['root_source_sha256'] == digest(ROOTS)
    assert data['script_sha256'] == digest(SOURCE / 'certify_global_ranks.py')
    cap, first = data['cap'], data['first_rank']
    assert (first, cap) == (4, 64)
    T = data['fresh_root_replay']['cutoff']
    assert T == 94 and F(T*T) > F(4*cap)/(1-F(cap,cap+1)**2)

    # Use a different mesh (width one) from the producer's width-two mesh.
    checked_roots = []
    root_signs = 0
    for m in range(T):
        rows = [v for v in roots_data['root_brackets'] if v['m'] == m]
        assert all(not (F(v['lo']) <= T <= F(v['hi'])) for v in rows)
        rows = [v for v in rows if F(v['hi']) < T]
        x = F(2) if m == 0 else (F(1,2) if m == 1 else F(m-1))
        sx = sign(ball(x).bessel_j(m)); root_signs += 1
        assert sx == 1
        crossings = []
        while x < T:
            y = min(x+1, F(T))
            sy = sign(ball(y).bessel_j(m)); root_signs += 1
            if sx != sy:
                crossings.append((x, y, sx, sy))
            x, sx = y, sy
        assert len(crossings) == len(rows)
        for n, (crossing, row) in enumerate(zip(crossings, rows), 1):
            left, right, sl, sr = crossing
            lo, hi = F(row['lo']), F(row['hi'])
            assert left <= lo < hi <= right
            assert row['n'] == n and row['multiplicity'] == (1 if m == 0 else 2)
            assert sign(ball(lo).bessel_j(m)) == sl
            assert sign(ball(hi).bessel_j(m)) == sr
            root_signs += 2
            checked_roots.append(row)
    lower = sorted(F(v['lo'])**2 for v in checked_roots for _ in range(v['multiplicity']))
    upper = sorted(F(v['hi'])**2 for v in checked_roots for _ in range(v['multiplicity']))
    print('independent width-one root mesh complete', len(checked_roots), root_signs, flush=True)

    phase_pairs = 0
    def phase(record, energy, threshold):
        nonlocal phase_pairs
        assert F(record['energy']) == energy
        assert F(record['threshold']) == threshold
        M = record['M']
        assert F(M*M) > energy
        positive, negative = record['positive_orders'], record['negative_orders']
        assert sorted(positive+negative) == list(range(M+1))
        expected = set(positive)
        x, c = ball(energy).sqrt(), ball(threshold)
        for m in range(M+1):
            J, Y = x.bessel_j(m), x.bessel_y(m)
            # Independent expression: q-c and (Y-cJ)*J have the same sign.
            sj, sw = sign(J), sign(Y-c*J)
            is_positive = sj == sw
            assert is_positive == (m in expected)
            phase_pairs += 1
        assert M in negative  # monotone order tail excludes every m>M
        return sum(1 if m == 0 else 2 for m in positive)

    previous = F(0)
    rank_tests = radial_tests = phase_cases = disk_tests = 0
    min_margin = cap
    for cell_index, cell in enumerate(data['cells'], 1):
        a, b = F(cell['left']), F(cell['right'])
        assert a == previous and a < b <= F(cap, cap+1)
        previous = b
        rows = {row['rank']: row for row in cell['phase_cases']}
        assert len(rows) == len(cell['phase_cases'])
        groups = cell['radial_ranks'] + cell['disk_ranks'] + list(rows)
        assert sorted(groups) == list(range(first,cap+1))
        for j in range(first,cap+1):
            rank_tests += 1
            if j in cell['radial_ranks']:
                assert a >= F(j,j+1)
                assert F(2*j+1,4)*(9-F(1,j*j)) > 4*j
                radial_tests += 1
                continue
            E, H = F(4*j)/(1-b*b), F(4*j)*a*a/(1-a*a)
            ou = bisect.bisect_right(lower,E)
            il = bisect.bisect_right(upper,H)
            if j in cell['disk_ranks']:
                margin = j-(ou-il)
                assert margin >= 1
                disk_tests += 1
            else:
                row = rows[j]
                assert row['disk_outer_upper'] == ou and row['disk_inner_lower'] == il
                assert row['required_gain'] == ou-il-j+1
                c = F(row['outer_phase']['threshold'])
                qo = phase(row['outer_phase'],E,c)
                qi = phase(row['inner_phase'],H,c)
                assert row['certified_gain'] == qi-qo
                margin = j-(ou-il+qo-qi)
                assert margin >= 1
                phase_cases += 1
            min_margin = min(min_margin,margin)
        if cell_index % 100 == 0:
            print('audited cells', cell_index, 'pairs', phase_pairs, flush=True)
    assert previous == F(cap,cap+1)
    assert rank_tests == data['rank_tests']
    assert radial_tests == data['radial_tests']
    assert phase_cases == data['phase_cases']
    assert phase_pairs == data['bessel_pairs']
    output = dict(status='passed independent complete Arb and exact arithmetic replay',
                  cap=cap, first_rank=first, precision_bits=ctx.prec,
                  cells=len(data['cells']), root_brackets=len(checked_roots),
                  root_signs=root_signs, root_mesh_width=1,
                  rank_tests=rank_tests, radial_tests=radial_tests,
                  disk_tests=disk_tests, phase_cases=phase_cases,
                  bessel_pairs=phase_pairs, minimum_integer_margin=min_margin,
                  receipt_sha256=digest(RECEIPT), roots_sha256=digest(ROOTS),
                  script_sha256=digest(Path(__file__)), elapsed_seconds=time.time()-started,
                  limits='Analytic comparison, Sturm completeness, angular-tail and radial lemmas are mathematical dependencies; not formal verification.')
    (HERE/'global_ranks_audit.json').write_text(json.dumps(output,indent=2)+'\n')
    print(json.dumps(output,indent=2),flush=True)


if __name__ == '__main__':
    run()
