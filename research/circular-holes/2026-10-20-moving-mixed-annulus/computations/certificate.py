"""Exact integer interval certificate for the m=64 radial comparison.

All intervals have dyadic denominator 2**512.  No floating point or
special-function library is used to decide any sign or count.
"""

from fractions import Fraction

S = 1 << 512


def q(num, den=1):
    """Dyadic enclosure of a rational number."""
    assert den > 0
    return (num * S // den, -((-num * S) // den))


def add(x, y):
    return (x[0] + y[0], x[1] + y[1])


def neg(x):
    return (-x[1], -x[0])


def scale(x, num, den=1):
    assert den > 0
    if num < 0:
        return scale(neg(x), -num, den)
    return (x[0] * num // den, -((-x[1] * num) // den))


def pad(x, radius):
    return (x[0] - radius, x[1] + radius)


def sign(x):
    assert x[0] > 0 or x[1] < 0, "sign not certified"
    return 1 if x[0] > 0 else -1


def absmax(x):
    return max(abs(x[0]), abs(x[1]))


def bessel(n, xnum, xden=1):
    """Enclose F_n and x J'_n/( (x/2)^n/n! ), with x=xnum/xden.

    F_n=J_n(x)/( (x/2)^n/n! ).  The first 201 series terms
    are summed.  For k>=201 the absolute-value ratios in both
    the function series and derivative series are below 1.
    Hence each alternating remainder is bounded by its first term.
    """
    term = q(1)
    value = term
    derivative = scale(term, n)
    for k in range(1, 201):
        term = scale(term, -xnum * xnum, 4 * xden * xden * k * (n + k))
        value = add(value, term)
        derivative = add(derivative, scale(term, n + 2 * k))
    tail = scale(term, -xnum * xnum, 4 * xden * xden * 201 * (n + 201))
    # For x <= 50, the ratios beyond term 201 are less than 1/50,
    # even with the factor n+2k in the differentiated series.
    value = pad(value, absmax(tail))
    derivative = pad(derivative, (n + 402) * absmax(tail))
    return value, derivative


def disk_counts():
    result = []
    for n in range(50):
        # J_n has no zero in (0,max(1,n)]; the sign there is positive.
        previous = 1
        count_dirichlet = 0
        for x in range(max(1, n), 50):
            current = sign(bessel(n, x)[0])
            count_dirichlet += current != previous
            previous = current
        value, derivative = bessel(n, 797, 16)
        current = sign(value)
        count_dirichlet += current != previous
        # Interlacing; this also includes the n=0 Neumann zero mode.
        count_neumann = count_dirichlet + (sign(value) != sign(derivative))
        result.append(count_neumann)
    return result


def annulus_counts():
    # a=867/1280, h=(1-a)/64=413/81920, b=(55488+413*l)/81920.
    E = 6400
    hnum = 413
    bden = 81920
    degree = 180
    remainder_denominator = 3 ** degree
    result = []
    worst_relative_width = Fraction(0)
    for n in range(80):
        u, v = q(1), q(0)       # v=u'/80
        previous = 1
        count = 0
        for ell in range(64):
            bnum = 55488 + 413 * ell
            d = [u, scale(v, 80 * hnum, bden)]
            for j in range(degree - 1):
                denom_j = (j + 2) * (j + 1)
                term = scale(d[j + 1], -hnum * (2 * j + 1), bnum * (j + 2))
                numerator_b = -hnum ** 2 * ((j * j - n * n) * bden ** 2 + E * bnum ** 2)
                denominator_b = bnum ** 2 * bden ** 2 * denom_j
                term = add(term, scale(d[j], numerator_b, denominator_b))
                if j >= 1:
                    term = add(term, scale(d[j - 1], -2 * E * hnum ** 3,
                                           bnum * bden ** 2 * denom_j))
                if j >= 2:
                    term = add(term, scale(d[j - 2], -E * hnum ** 4,
                                           bnum ** 2 * bden ** 2 * denom_j))
                d.append(term)
            sum_u = q(0)
            sum_v = q(0)
            for j, coefficient in enumerate(d):
                sum_u = add(sum_u, coefficient)
                sum_v = add(sum_v, scale(coefficient, j))
            sum_v = scale(sum_v, bden, 80 * hnum)
            # On |r-b|<=1/64, the matrix for (u,u'/80) has infinity
            # norm <300, hence the solution norm is <=256 times
            # its value at b.  h/(1/64)=413/1280<1/3.
            # The common tail bound 384*norm/3**degree covers both
            # the degree-180 u polynomial and degree-179 v polynomial.
            norm = max(absmax(u), absmax(v))
            tail = (384 * norm + remainder_denominator - 1) // remainder_denominator
            u, v = pad(sum_u, tail), pad(sum_v, tail)
            current = sign(u)
            count += current != previous
            previous = current
            sep = min(abs(u[0]), abs(u[1]))
            width = Fraction(u[1] - u[0], sep)
            worst_relative_width = max(worst_relative_width, width)
        result.append(count)
    assert worst_relative_width < Fraction(1, 10 ** 20)
    return result


def total(counts):
    return counts[0] + 2 * sum(counts[1:])


if __name__ == "__main__":
    disk = disk_counts()
    print("disk modal counts:", disk, flush=True)
    print("disk total:", total(disk), flush=True)
    annulus = annulus_counts()
    print("annulus modal counts:", annulus, flush=True)
    print("annulus total:", total(annulus), flush=True)
    print("combined total:", total(disk) + total(annulus), flush=True)
    assert total(disk) == 646
    assert total(annulus) == 854
    assert total(disk) + total(annulus) <= 1523
