"""Count full-height interior ribbons in the cell-fraction test by exact path inertia.

Run with no arguments for the benchmarks, or use --levels 100,200,4096,...
to supply the cross-section from left to right. Zero levels split the path.
Any child field bounded above by the ribbon, including arbitrary changes
along its height, passes when alpha*lost material + 25*lost wall incidences
stays within the reported cost reserve. Material is the sum of cell fractions.
"""

import argparse
from fractions import Fraction as F
from functools import lru_cache
from math import ceil, floor, isqrt

from check_cells import pi_bounds


SIDE = 23_000
QUANT = 4096
G = F(7200, 718301)
V = F(9, 799)
ALPHA = F(10027, 10000)
WALL = 25
PI_LO, PI_HI = pi_bounds()


def path_count(diagonal, threshold):
    """Inclusive count of a Jacobi path with off-diagonal -1."""
    determinant, previous_determinant = 1, 0
    previous_denominator = 1
    last_sign = 1
    changes = 0
    for entry in diagonal:
        shift = entry - threshold
        # D_i times the product of denominators of the first i shifted entries.
        next_determinant = (shift.numerator * determinant
                            - shift.denominator * previous_denominator * previous_determinant)
        if next_determinant:
            sign = 1 if next_determinant > 0 else -1
            changes += sign != last_sign
            last_sign = sign
        previous_determinant, determinant = determinant, next_determinant
        previous_denominator = shift.denominator
    # Nonempty irreducible paths have simple eigenvalues. Internal zeros
    # separate opposite signs. A final zero adds the threshold eigenvalue.
    return changes + (determinant == 0)


def horizontal_paths(levels):
    if len(levels) > SIDE-2 or any(not 0 <= q <= QUANT for q in levels):
        raise ValueError("ribbon must fit strictly between host side walls, with levels 0..4096")
    paths = []
    current = []
    for q in levels:
        if q:
            current.append(2 + V * (F(QUANT, q) - 1))
        elif current:
            paths.append(current)
            current = []
    if current:
        paths.append(current)
    return paths


@lru_cache(maxsize=None)
def threshold_bounds(k):
    """Outward dyadic bounds for g - 4 sin^2(pi*k/(2*m)) near the low band."""
    if k == 0:
        return G, G
    # The sine is increasing on this interval; Taylor's alternating
    # series encloses it at the two argument endpoints.
    x = PI_LO*k/(2*SIDE)
    z = PI_HI*k/(2*SIDE)
    if z > F(1, 10):
        raise ValueError("frequency outside the certified Taylor interval")
    sin_lo = x - x**3/6 + x**5/120 - x**7/5040
    sin_hi = z - z**3/6 + z**5/120
    lo, hi = G - 4*sin_hi**2, G - 4*sin_lo**2
    scale = 2**55
    return F(floor(lo*scale), scale), F(ceil(hi*scale), scale)


def ribbon_count(levels):
    paths = horizontal_paths(levels)

    @lru_cache(maxsize=None)
    def at(k):
        lo, hi = threshold_bounds(k)
        lower = sum(path_count(path, lo) for path in paths)
        upper = lower if lo == hi else sum(path_count(path, hi) for path in paths)
        return lower, upper

    # sin(pi*k/(2m)) >= k/m excludes every k at or above this cut.
    end = 1 + isqrt(floor(G * SIDE**2 / 4))
    if PI_HI*(end-1)/(2*SIDE) > F(1, 10) or end > SIDE:
        raise ArithmeticError("search interval exceeds the certified sine range")
    low_total = high_total = 0
    for rank in range(1, at(0)[0] + 1):
        for bound in (0, 1):
            left, right = 0, end
            while right-left > 1:
                mid = (left+right)//2
                if at(mid)[bound] >= rank:
                    left = mid
                else:
                    right = mid
            # For a lower bound, left is surely counted; for an upper
            # bound, right is surely excluded. Frequencies start at zero.
            if bound == 0:
                low_total += left+1
            else:
                high_total += right
    return low_total, high_total


def tapered(width, ramp):
    """Positive linear ramps rounded down to integer levels, with a full plateau."""
    if not 0 < 2*ramp < width:
        raise ValueError("the two ramps must leave a plateau")
    return [QUANT*min(i+1, width-i, ramp+1)//(ramp+1) for i in range(width)]


def benchmark_profiles():
    left = tapered(48, 10)
    right = tapered(56, 14)
    return {
        "taper-40-10": tapered(40, 10),
        "taper-80-20": tapered(80, 20),
        "taper-120-25": tapered(120, 25),
        "two-lobes-joined": left + [QUANT//16]*4 + right,
        "two-lobes-separated": left + [0]*4 + right,
    }


def ribbon_cost(levels):
    columns = sum(q > 0 for q in levels)
    return ALPHA*SIDE*F(sum(levels), QUANT) + WALL*2*columns


def report(name, levels):
    nlo, nhi = ribbon_count(levels)
    if not any(levels):
        print(f"{name}: empty ribbon, count 0")
        return
    first = next(i for i, q in enumerate(levels) if q)
    last = len(levels) - next(i for i, q in enumerate(reversed(levels)) if q)
    rectangle_lo, rectangle_hi = ribbon_count([QUANT]*(last-first))
    columns = sum(q > 0 for q in levels)
    cost = ribbon_cost(levels)
    budget_lo, budget_hi = (G*cost/(4*pi) for pi in (PI_HI, PI_LO))
    reserve = cost - 4*PI_HI*nhi/G
    print(f"{name}: width {len(levels)}, occupied columns {columns}, level sum {sum(levels)}")
    print(f"  ribbon count [{nlo}, {nhi}], enclosing full rectangle "
          f"[{rectangle_lo}, {rectangle_hi}], budget floors "
          f"[{int(budget_lo)}, {int(budget_hi)}]")
    if reserve >= 0:
        print(f"  cost loss allowed {floor(reserve)}, interior full-cell equivalents "
              f"{floor(reserve/ALPHA)}")
        # At most two endpoint incidences per occupied column can be lost.
        # Each arbitrary changed site loses at most one unit of material.
        count_by_site = floor(reserve/(ALPHA+WALL))
        count_by_walls = floor((reserve-2*columns*WALL)/ALPHA)
        allowed_changes = min(SIDE*columns, max(count_by_site, count_by_walls))
        print(f"  arbitrary changed cells allowed {allowed_changes}")
    else:
        print("  upper count does not certify this field")


def shifted_envelope(levels, max_shift):
    """Dominate every row translation of levels by 0,...,max_shift."""
    return [
        max(levels[max(0, x-max_shift):min(len(levels), x+1)])
        for x in range(len(levels) + max_shift)
    ]


def wandering_benchmark(levels):
    cost = ribbon_cost(levels)  # horizontal translations preserve both wall incidences
    budget = floor(G*cost/(4*PI_HI))
    for shift in (10, 11):
        upper_profile = shifted_envelope(levels, shift)
        lower, upper = ribbon_count(upper_profile)
        rectangle = ribbon_count([QUANT]*len(upper_profile))
        reserve = floor(cost - 4*PI_HI*upper/G)
        print(f"taper-80-20 with independent shifts 0..{shift} per row: "
              f"envelope [{lower}, {upper}], full rectangle {rectangle[1]}, "
              f"child budget {budget}, cost reserve {reserve}")
        if (shift == 10 and upper > budget) or (shift == 11 and lower <= budget):
            raise ArithmeticError("wandering ribbon transition disagrees")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--levels", help="comma-separated cross-section levels 0..4096")
    args = parser.parse_args()
    if args.levels is not None:
        report("supplied profile", [int(q) for q in args.levels.split(",")])
        return
    if [path_count([F(2)]*n, F(2)) for n in range(1, 5)] != [1, 1, 2, 2]:
        raise ArithmeticError("path Sturm check at zero determinants")
    profiles = benchmark_profiles()
    separated = ribbon_count(profiles["two-lobes-separated"])
    pieces = [ribbon_count(tapered(w, r)) for w, r in ((48, 10), (56, 14))]
    if separated != tuple(sum(pair) for pair in zip(*pieces)):
        raise ArithmeticError("disconnected ribbon additivity")
    for name, levels in profiles.items():
        report(name, levels)
    wandering_benchmark(profiles["taper-80-20"])


if __name__ == "__main__":
    main()
