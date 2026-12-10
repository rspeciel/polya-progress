#!/usr/bin/env python3
"""Exact rational, continuum lower-Schur certificate for a conformal disk path.

No external packages. All matrices and elimination signs use Fraction.
The accompanying RESULT.md proves the infinite-tail and interval bounds.
"""
from fractions import Fraction as F
from math import comb, gcd
from functools import lru_cache
import argparse
import json
from pathlib import Path
import time


def mul(p, q):
    r = [0] * (len(p) + len(q) - 1)
    for i, x in enumerate(p):
        for j, y in enumerate(q):
            r[i + j] += x * y
    return tuple(r)


@lru_cache(None)
def jacobi(n, m):
    """P_n^(1,m)(2s-1), with integer coefficients."""
    ans = [0] * (n + 1)
    for j in range(n + 1):
        c = comb(n + 1, j) * comb(n + m, n - j)
        for ell in range(n - j + 1):
            ans[j + ell] += c * comb(n - j, ell) * (-1) ** (n - j - ell)
    return tuple(ans)


def energy(label):
    m, n = label
    return F(4 * (n + 1) ** 2, 2 * n + abs(m) + 2)


@lru_cache(None)
def radial(ni, mi, nj, mj, power):
    poly = mul(mul(jacobi(ni, mi), jacobi(nj, mj)), (1, -2, 1))
    return sum((F(c, power + ell + 1) for ell, c in enumerate(poly)), F(0))


@lru_cache(None)
def complex_mass_coeff(i, j):
    mi, ni = i
    mj, nj = j
    out = [F(0)] * 3
    for p, q, power_a in ((0, 0, 0), (2, 0, 1), (0, 2, 1), (2, 2, 2)):
        if mi != mj + p - q:
            continue
        radial_power = (abs(mi) + abs(mj) + p + q) // 2
        out[power_a] += radial(ni, abs(mi), nj, abs(mj), radial_power)
    return tuple(out)


def block_coeff(i, j, sine):
    m, n = i
    ell, q = j
    plus = complex_mass_coeff(i, j)
    if m == 0 or ell == 0:
        return plus
    minus = complex_mass_coeff(i, (-ell, q))
    return tuple((a - b if sine else a + b) / 2 for a, b in zip(plus, minus))


def block_energy(i):
    return energy(i) if i[0] == 0 else energy(i) / 2


def evaluate(p, a):
    return p[0] + a * p[1] + a * a * p[2]


def labels(lo, hi, parity, sine):
    ans = []
    for degree in range(lo, hi + 1):
        for m in range(degree % 2, degree + 1, 2):
            if m % 2 == parity and (m != 0 or not sine):
                ans.append((m, (degree - m) // 2))
    return ans


def inertia_fraction(matrix):
    """Exact symmetric congruence, including zero diagonal pivots."""
    a = [row[:] for row in matrix]
    pos = neg = zero = 0
    while a:
        n = len(a)
        pivot = next((i for i in range(n) if a[i][i]), None)
        if pivot is not None:
            if pivot:
                a[0], a[pivot] = a[pivot], a[0]
                for row in a:
                    row[0], row[pivot] = row[pivot], row[0]
            d = a[0][0]
            pos += d > 0
            neg += d < 0
            a = [[a[i][j] - a[i][0] * a[0][j] / d
                  for j in range(1, n)] for i in range(1, n)]
        else:
            pair = next(((i, j) for i in range(n) for j in range(i + 1, n)
                         if a[i][j]), None)
            if pair is None:
                zero += n
                break
            i, j = pair
            order = [i, j] + [ell for ell in range(n) if ell not in (i, j)]
            a = [[a[x][y] for y in order] for x in order]
            b = a[0][1]
            pos += 1
            neg += 1
            a = [[a[x][y] - (a[x][0] * a[1][y] + a[x][1] * a[0][y]) / b
                  for y in range(2, n)] for x in range(2, n)]
    return dict(positive=pos, negative=neg, zero=zero)


def inertia(matrix):
    """Fraction-free symmetric elimination; exact quotient checks at every step."""
    common = 1
    for row in matrix:
        for x in row:
            common = common // gcd(common, x.denominator) * x.denominator
    a = [[x.numerator * (common // x.denominator) for x in row] for row in matrix]
    previous = 1
    pos = neg = 0
    while a:
        n = len(a)
        pivot = next((i for i in range(n) if a[i][i]), None)
        if pivot is None:
            rest = inertia_fraction([[F(x, previous) for x in row] for row in a])
            return dict(positive=pos + rest["positive"], negative=neg + rest["negative"], zero=rest["zero"])
        if pivot:
            a[0], a[pivot] = a[pivot], a[0]
            for row in a:
                row[0], row[pivot] = row[pivot], row[0]
        d = a[0][0]
        positive = (d > 0) == (previous > 0)
        pos += positive
        neg += not positive
        out = [[0] * (n - 1) for _ in range(n - 1)]
        for i in range(1, n):
            for j in range(i, n):
                value, remainder = divmod(d * a[i][j] - a[i][0] * a[0][j], previous)
                assert remainder == 0
                out[i - 1][j - 1] = out[j - 1][i - 1] = value
        a = out
        previous = d
    return dict(positive=pos, negative=neg, zero=0)


def prepare(cutoff):
    blocks = []
    for sine in (False, True):
        for parity in (0, 1):
            p = labels(0, cutoff - 1, parity, sine)
            q = labels(cutoff, cutoff + 5, parity, sine)
            pp = [[block_coeff(i, j, sine) for j in p] for i in p]
            pq = [[block_coeff(i, j, sine) for j in q] for i in p]
            blocks.append((p, q, pp, pq, sine, parity))
    return blocks


def check_point(blocks, cutoff, rank, a, epsilon, inflation=F(1)):
    alpha = 1 + a * a / 3
    beta = 4 * rank * inflation
    delta = alpha - epsilon - beta / (cutoff * cutoff) * (1 + a) ** 2
    if delta <= 0:
        return dict(ok=False, reason="tail_not_positive", delta=str(delta))
    result = []
    for p, q, pp, pq, sine, parity in blocks:
        mass = [[evaluate(c, a) for c in row] for row in pp]
        cross = [[evaluate(c, a) for c in row] for row in pq]
        tail_e = [block_energy(i) for i in q]
        s = [[(alpha - epsilon) * block_energy(p[i]) * (i == j)
              - beta * mass[i][j]
              - beta ** 2 / delta * sum(
                  (cross[i][ell] * cross[j][ell] / tail_e[ell]
                   for ell in range(len(q))), F(0))
              for j in range(len(p))] for i in range(len(p))]
        sig = inertia(s)
        sig.update(sine=sine, parity=parity, retained_dimension=len(p), shell_dimension=len(q))
        result.append(sig)
    nonpositive = sum(b["negative"] + b["zero"] for b in result)
    return dict(ok=nonpositive <= rank - 1, a=str(a), epsilon=str(epsilon),
                inflation=str(inflation), delta=str(delta), nonpositive=nonpositive, blocks=result)


def self_checks():
    assert jacobi(0, 0) == (1,)
    assert jacobi(1, 0) == (-1, 3)
    assert jacobi(1, 2) == (-3, 5)
    for m in range(5):
        for n in range(5):
            d = 2 * n + m + 2
            mass = complex_mass_coeff((m, n), (m, n))[0]
            assert mass / energy((m, n)) == F(1, 2 * (d - 1) * (d + 1))
            neighbor = complex_mass_coeff((m, n), (m, n + 1))[0]
            # Square the normalized off-diagonal formula to keep arithmetic rational.
            assert neighbor * neighbor / (energy((m, n)) * energy((m, n + 1))) == F(
                1, 16 * (d + 1) ** 2 * d * (d + 2))
            assert neighbor < 0
    for degree in range(6):
        for m in range(-degree, degree + 1, 2):
            i = (m, (degree - abs(m)) // 2)
            for other in range(degree + 7, degree + 10):
                for ell in range(-other, other + 1, 2):
                    j = (ell, (other - abs(ell)) // 2)
                    assert complex_mass_coeff(i, j) == (0, 0, 0)
    assert inertia([[F(0), F(1)], [F(1), F(0)]]) == dict(positive=1, negative=1, zero=0)
    assert inertia([[F(1), F(1)], [F(1), F(1)]]) == dict(positive=1, negative=0, zero=1)
    for n in range(1, 8):
        matrix = [[F(((i + j) ** 2 + 3 * i * j + 2) % 13 - 6, i + j + 1)
                   for j in range(n)] for i in range(n)]
        assert inertia(matrix) == inertia_fraction(matrix)


def outer_disk_baseline(blocks, rank):
    threshold = F(100 * rank, 21)
    signatures = []
    for p, q, pp, pq, sine, parity in blocks:
        matrix = [[block_energy(p[i]) * (i == j) - threshold * pp[i][j][0]
                   for j in range(len(p))] for i in range(len(p))]
        signatures.append(inertia(matrix))
    negative = sum(s["negative"] for s in signatures)
    return dict(disk_ritz_threshold=str(threshold), disk_ritz_negative_count=negative,
                strict_upper_bound_on_lambda_k_proved=negative >= rank,
                endpoint_area_to_enclosing_disk_area="21/25",
                enclosing_disk_lower_bound_insufficient=negative >= rank,
                block_inertias=signatures)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--rank", type=int, default=10)
    parser.add_argument("--cutoff", type=int, default=12)
    parser.add_argument("--cells", type=int, default=32)
    parser.add_argument("--point", action="store_true")
    parser.add_argument("--baseline-only", action="store_true")
    parser.add_argument("--output", default="certificate.json")
    args = parser.parse_args()
    start = time.monotonic()
    self_checks()
    blocks = prepare(args.cutoff)
    if args.baseline_only:
        result = outer_disk_baseline(blocks, args.rank)
        Path(args.output).write_text(json.dumps(result, indent=2) + "\n")
        print(json.dumps(result, indent=2))
        return
    if args.point:
        checks = [check_point(blocks, args.cutoff, args.rank, F(1, 3), F(0))]
    else:
        halfwidth = F(1, 6 * args.cells)
        checks = []
        for j in range(args.cells):
            a = F(2 * j + 1, 6 * args.cells)
            alpha = 1 + a * a / 3
            # Entire parameter cell: rho(parameter) <= inflation * rho(center).
            inflation = alpha / (alpha - F(2, 9) * halfwidth) * (1 + halfwidth / (1 - a)) ** 2
            item = check_point(blocks, args.cutoff, args.rank, a, F(0), inflation)
            checks.append(item)
            print(f"cell {j+1}/{args.cells}: a={a}, nonpositive={item.get('nonpositive')}, ok={item['ok']}", flush=True)
    record = dict(status="passed" if all(x["ok"] for x in checks) else "inconclusive",
                  exact_arithmetic=True, rank=args.rank, cutoff=args.cutoff,
                  interval_method="pointwise normalized-weight domination",
                  cells=0 if args.point else args.cells, parameter_interval=["0", "1/3"],
                  point_only=args.point, elapsed_seconds=time.monotonic()-start,
                  self_checks="passed", checks=checks)
    Path(args.output).write_text(json.dumps(record, indent=2) + "\n")
    print(json.dumps({k: v for k, v in record.items() if k != "checks"}, indent=2))
    if record["status"] != "passed":
        raise SystemExit(1)


if __name__ == "__main__":
    main()
