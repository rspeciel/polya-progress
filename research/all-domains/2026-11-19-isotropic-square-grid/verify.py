"""Prove the closed-count budget for 1 <= t <= 1024 on the isotropic grid.

All spectral and geometric comparisons use integers or rational numbers.
The interval endpoints for squared frequency have denominator GRID.
Endpoint form matrices are stored as integers in multiples of 1/SCALE.
"""

from collections import Counter
from fractions import Fraction as F
from math import isqrt


SCALE = 2**55
GRID = 10**8
TOP = 1024
LENGTH_LO = F(2414213562373095, 10**15)
LENGTH_HI = LENGTH_LO + F(1, 10**15)
PI_LO = F(103993, 33102)
PI_HI = F(355, 113)
AREA_COEFFICIENT = PI_LO * (1 + 2 * LENGTH_LO) / 4


def check_constants():
    """Machin's identity and alternating series enclose pi."""
    def atan_bounds(q):
        partial = sum(F((-1)**i, (2*i+1) * q**(2*i+1)) for i in range(10))
        return partial, partial + F(1, 21*q**21)

    left, right = atan_bounds(5), atan_bounds(239)
    if not (PI_LO < 16*left[0] - 4*right[1] <=
            16*left[1] - 4*right[0] < PI_HI):
        raise ArithmeticError("pi enclosure")
    if not (0 < (LENGTH_LO - 1)**2 < 2 < (LENGTH_HI - 1)**2):
        raise ArithmeticError("link length enclosure")


def floor_root(value):
    return isqrt(value.numerator // value.denominator)


def lower_scaled(value):
    return value.numerator * SCALE // value.denominator


def add_matrices(left, right):
    return [[x+y for x, y in zip(a, b)] for a, b in zip(left, right)]


def eliminate(matrix, interior):
    """Upper inertia cost and lower form after eliminating interior coordinates."""
    work = [row[:] for row in matrix]
    size = len(work)
    cost = 0
    for k in range(interior):
        index = max(range(k, interior), key=lambda i: abs(work[i][i]))
        if index != k:
            work[k], work[index] = work[index], work[k]
            for row in work:
                row[k], row[index] = row[index], row[k]
        pivot = work[k][k]
        if pivot == 0:
            pivot = -1  # Decrease the diagonal by one fixed-point unit.
        cost += pivot < 0
        pivot_row = work[k]
        remaining = size-k-1
        for i in range(k+1, size):
            row = work[i]
            entry = row[k]
            for j in range(i, size):
                # Rounded upward by less than one unit, for either pivot sign.
                updated = row[j] - entry * pivot_row[j] // pivot
                row[j] = updated
                work[j][i] = updated
            row[i] -= remaining  # A lower matrix by the row-sum norm.
    return cost, [row[interior:] for row in work[interior:]]


def middle_schur(pivot, coupling):
    size = len(pivot)
    matrix = [a[:] + b[:] for a, b in zip(pivot, coupling)]
    matrix += [b[:] + [0]*size for b in coupling]
    return eliminate(matrix, size)


def segment(modes, masses, energy, trace_cost, lower_length, upper_length,
            dirichlet_wall, depth):
    """Cost and endpoint matrix on one constant transverse-wall segment."""
    size = len(modes)
    short = lower_length / 2**depth
    long = upper_length / 2**depth
    potential = [[trace_cost if dirichlet_wall else F(0)
                  for _ in modes] for _ in modes]
    for i, mode in enumerate(modes):
        potential[i][i] += masses[i] * (mode**2 - energy)
    norm = max(sum(abs(x) for x in row) for row in potential)
    gap = 1/(2*long) - long*energy
    if gap <= 0:
        raise ArithmeticError("nonpositive zero-node bound")
    penalty = (long-short)*energy + long**2 * norm**2 / gap
    diagonal = [[0]*size for _ in modes]
    coupling = [[0]*size for _ in modes]
    for i in range(size):
        for j in range(size):
            mass = short*potential[i][j] - (penalty if i == j else 0)
            stiffness = masses[i]/(PI_HI**2 * long) if i == j else 0
            diagonal[i][j] = lower_scaled(stiffness + mass/3)
            coupling[i][j] = lower_scaled(-stiffness + mass/6)
        diagonal[i][i] -= 2*size
    cost = 0
    for _ in range(depth):
        added, correction = middle_schur(add_matrices(diagonal, diagonal), coupling)
        cost = 2*cost + added
        diagonal = add_matrices(diagonal, correction)
        coupling = correction
    return diagonal, coupling, cost


def row_count(energy, parity, periods):
    """Per-cell upper count for the finite comparison in one transverse parity."""
    top_mode = floor_root(energy)
    # Retain all open modes and the next closed mode of this parity.
    modes = list(range(parity, top_mode+3, 2))
    first = modes[-1]+2
    stop = first+100
    tail = sum(2/(F(j*j)-energy) for j in range(first, stop, 2))
    x = stop-2
    tail += F(x)/(x*x-energy)
    trace_cost = 1/tail
    masses = [F(1) if j == 0 else F(1, 2) for j in modes]
    depth = 11 + 2*max(0, top_mode.bit_length()-1)
    pieces = [
        segment(modes, masses, energy, trace_cost, F(1), F(1), False, depth),
        segment(modes, masses, energy, trace_cost, LENGTH_LO, LENGTH_HI, True, depth),
    ]
    cost = periods * sum(piece[2] for piece in pieces)
    size = len(modes)
    if periods == 1:
        left, off_left, _ = pieces[0]
        right, off_right, _ = pieces[1]
        joined = [[0]*(3*size) for _ in range(3*size)]
        for i in range(size):
            for j in range(size):
                joined[i][j] = left[i][j]
                joined[i+size][j+size] = left[i][j]+right[i][j]
                joined[i+2*size][j+2*size] = right[i][j]
                joined[i+size][j] = joined[i][j+size] = off_left[i][j]
                joined[i+size][j+2*size] = joined[i+2*size][j+size] = off_right[i][j]
        added, _ = eliminate(joined, 3*size)
        return F(cost+added)
    carry = [[0]*size for _ in range(size)]
    for _ in range(periods):
        for diagonal, coupling, _ in pieces:
            added, correction = middle_schur(add_matrices(carry, diagonal), coupling)
            cost += added
            carry = add_matrices(diagonal, correction)
    added, _ = eliminate(carry, size)
    return F(cost+added, periods)


def separated_failures():
    """Jump sweep after moving every exact threshold weakly to the left."""
    end = TOP**2 * GRID
    # Pack the event multiplicity in the two least significant bits.
    events = []
    for i in range(TOP+1):
        for j in range(isqrt(TOP**2-i*i)+1):
            events.append(4*(i*i+j*j)*GRID + 1)
    for i in range(3*TOP+1):
        a = 2*GRID*i*i
        # floor(GRID*i^2*(3-2sqrt(2))).
        offset = 3*GRID*i*i - isqrt(2*a*a) - (i != 0)
        if offset > end:
            break
        for j in range(1, isqrt((end-offset)//GRID)+1):
            events.append(4*(offset+j*j*GRID)+2)
    events.sort()
    failures = []
    count = 0
    start = 0
    while start < len(events):
        lo = events[start]//4
        while start < len(events) and events[start]//4 == lo:
            count += events[start] % 4
            start += 1
        hi = events[start]//4 if start < len(events) else end+1
        if lo >= GRID and AREA_COEFFICIENT.numerator * lo < count*GRID*AREA_COEFFICIENT.denominator:
            # First integral grid coordinate that pays for this count.
            cut = -((-count*GRID*AREA_COEFFICIENT.denominator)//AREA_COEFFICIENT.numerator)
            failures.append((lo, min(hi, cut)))
    return len(events), failures


def certify_interval(lo, hi, depth=0):
    upper = F(hi, GRID)
    budget = AREA_COEFFICIENT * F(lo, GRID)
    vertical = sum(1+floor_root(LENGTH_HI**2 * (upper-j*j))
                   for j in range(1, floor_root(upper)+1))
    for periods in (1, 4):
        count = vertical + sum(row_count(upper, p, periods) for p in (0, 1))
        if count <= budget:
            return [(periods, budget-count)]
    if depth >= 9 or hi-lo < 2:
        raise ArithmeticError(("uncertified interval", lo, hi, count, budget))
    middle = (lo+hi)//2
    return (certify_interval(lo, middle, depth+1)
            + certify_interval(middle, hi, depth+1))


def main():
    check_constants()
    event_count, failures = separated_failures()
    leaves = [leaf for lo, hi in failures for leaf in certify_interval(lo, hi)]
    print("Unmerged lattice events:", event_count)
    print("Intervals requiring a coupled comparison:", len(failures))
    print("Coupled leaves by row block length:", sorted(Counter(p for p, _ in leaves).items()))
    print("Least reserve above the coupled count:", min(reserve for _, reserve in leaves))


if __name__ == "__main__":
    main()
