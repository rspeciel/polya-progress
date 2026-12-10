"""Certify the two arc-density bounds using integer arithmetic alone.

Run from the project root with
python3 -B research/matrix-area/2026-11-19-cyclic-momentum-inertia/verify_arc_bounds.py

The variables are angle psi in [1/4, pi/2] and normalized arc width x in
[0,1]. The density to bound below is

  f(x) = (psi/sin(psi)) sin(psi*x) (b + cos(psi*x)^2/b),
  b^2  = sin(psi*(1-x)) sin(psi*(1+x)).

The spatial bins have width 1/N. The psi bins have width 1/P. All angles
in the trigonometric enclosures have integer numerators over D = N*P.
The endpoint x = 1 need not have a finite density value. All density and
integral bounds are unaffected by finite endpoint sets.
"""

from functools import lru_cache
from math import isqrt


N = 400
P = 200
D = N * P
B = 100_000


@lru_cache(maxsize=None)
def sine_at(numerator):
    """Enclose B*sin(numerator/D), intersecting its lower bound with zero.

    Only true parameters with nonnegative sine are used. Endpoints of the
    enclosing parameter boxes can cross pi. The justification for clipping
    the lower bound in that case is in sine_on_interval.
    """
    term = 10**7 * numerator // D
    total = term
    for k in range(1, 12):
        term = term * numerator**2 // (D**2 * 2*k * (2*k + 1))
        total += (-1)**k * term

    # Every angle is at most 3.15. The initial scaled term error is < 1.
    # The first recurrence multiplier is < 1.66 and all later ones < 0.5,
    # so every scaled term error is < 3. The sum through degree 23 has
    # truncation error <= 3.15**25/25! < 10**(-7). The resulting error
    # at scale 10**7 is < 40. The extra units allow outward rounding.
    return max(0, (total - 40) // 100 - 1), min(B, (total + 40) // 100 + 1)


def sine_on_interval(left, right):
    """Enclose scaled sine on [left/D,right/D] intersected with [0,pi]."""
    left_bounds = sine_at(left)
    right_bounds = sine_at(right)
    # On [0,3.15] the only interior critical point is the maximum at pi/2.
    # For true angles <= pi, a lower endpoint enclosure that crosses below
    # zero may be replaced by zero. The final psi box goes beyond pi/2,
    # so a product with 1+x can go beyond pi. The full box's maximum still
    # bounds the restricted maximum, and the minimum may be clipped at zero.
    contains_possible_maximum = left * 10_000 <= 15_709 * D and right * 10_000 >= 15_707 * D
    lower = min(left_bounds[0], right_bounds[0])
    upper = B if contains_possible_maximum else max(left_bounds[1], right_bounds[1])
    return lower, upper


def density_bounds(psi_index, upper_sine_psi):
    """Return integer lower bounds for B*f on all N spatial bins."""
    j = psi_index
    result = []
    for i in range(N):
        sine_low, sine_high = sine_on_interval(j*i, (j+1)*(i+1))
        minus_low, minus_high = sine_on_interval(j*(N-i-1), (j+1)*(N-i))
        plus_low, plus_high = sine_on_interval(j*(N+i), (j+1)*(N+i+1))
        cosine_squared = B**2 - sine_high**2
        low_b = isqrt(minus_low * plus_low)
        high_b = 1 + isqrt(minus_high * plus_high)
        # b+c^2/b >= 2*c also applies, and both bounds are at scale B.
        bracket = max(low_b + cosine_squared // high_b, 2 * isqrt(cosine_squared))
        result.append(j * sine_low * bracket // (P * upper_sine_psi))
    return result


def verify():
    min_pair = min_half = None
    for j in range(50, 315):
        if j < 220:
            left, right = 364, 632
        elif j < 266:
            left, right = 344, 592
        else:
            left, right = 312, 516
        upper = sine_on_interval(j*N, (j+1)*N)[1]
        density = density_bounds(j, upper)

        # t in [h/N,(h+1)/N], x in [i/N,(i+1)/N]. Then t-x lies
        # in the union of spatial bins h-i-1 and h-i (up to endpoints).
        # If either is outside [0,1], bound its density by zero.
        for h in range(left, right):
            pair = sum(
                min(density[i], density[h-i-1], density[h-i])
                for i in range(max(0, h-N+1), min(h, N))
            )
            candidate = (2 * pair - N * upper, j, h)
            min_pair = candidate if min_pair is None else min(min_pair, candidate)

        # d > (right-left)/N, b <= (1-d)*N/2 <= b+1. The centered
        # interval I of width d contains bins b+1,...,N-b-2. Any subset
        # of I with length d/2 meets their union in length at least
        # 1/2-(b+2)/N. Its integral is at least the sum of that many
        # bin-lower-bounds, in increasing order, divided by N*B.
        for b in range((N-right+left)//2 + 1):
            inner = sorted(density[b+1 : N-b-1])
            half = sum(inner[: N//2-b-2])
            candidate = (4 * half - N * upper, j, b)
            min_half = candidate if min_half is None else min(min_half, candidate)

    print("Minimum pair residual (integer numerator, psi bin, sum bin):", min_pair)
    print("Minimum half-mass residual (integer numerator, psi bin, interval bin):", min_half)
    if min_pair[0] <= 0 or min_half[0] <= 0:
        raise ArithmeticError("The grid did not certify both bounds")


if __name__ == "__main__":
    verify()
