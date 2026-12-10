"""Certify the square obstruction by integer arithmetic and outward rounding.

All trace sums are unnormalized. The common positive normalization C does
not affect signs. No numerical eigensolver or third-party package is used.
"""
from fractions import Fraction as Q
from math import isqrt

DEN = 10**9
D = 32
SHELL = 1100


def down(value):
    """Round down in units of 1/DEN, returning an integer."""
    value = Q(value) * DEN
    return value.numerator // value.denominator


def up(value):
    return -down(-value)


def require(condition, message):
    if not condition:
        raise ArithmeticError(message)


def resolvent(i, j):
    return Q(D * D, D * D + i*i + j*j)


def derivative_neighbors(i, j):
    # The two coordinates have disjoint support. Keep nearest sine indices.
    for axis, k in enumerate((i, j)):
        for ell in (k - 1, k + 1):
            if ell > 0:
                a, b = (ell, j) if axis == 0 else (i, ell)
                square_lower = Q(8 * (k*ell)**2, 5 * D**2 * (ell*ell-k*k)**2)
                yield a, b, square_lower


def chebyshev_basis(r):
    x = 4*r - 3
    terms = [Q(1), x]
    while len(terms) < 5:
        terms.append(2*x*terms[-1] - terms[-2])
    return terms


def positive_definite(matrix):
    # Exact symmetric Schur elimination; fail on nonpositive pivots.
    work = [[Q(v) for v in row] for row in matrix]
    for k, row in enumerate(work):
        pivot = row[k]
        if pivot <= 0:
            return False
        for i in range(k + 1, len(work)):
            factor = work[i][k] / pivot
            for j in range(k + 1, len(work)):
                work[i][j] -= factor * row[j]
    return True


def verify():
    modes = [(i, j) for i in range(1, isqrt(SHELL) + 1)
             for j in range(1, isqrt(SHELL - i*i) + 1)]
    rank = len(modes)
    p_lower = Q(4*rank*7, 22*D*D)
    p_upper = Q(4*rank, 3*D*D)
    require(rank == 831 and p_lower > Q(100, 99), "objective too small")
    require(p_upper < Q(4*2150618428331, 6596868440064), "mass cap")
    neutral = [[0]*3 for _ in range(2)]
    cross_upper = [0, 0]
    derivative = [0, 0]
    neg = absolute = 0
    degree_nine = [[0]*5 for _ in range(5)]
    filter_upper = 0
    for i, j in modes:
        r = resolvent(i, j)
        delta = r - Q(1, 2)
        z = 4*delta
        neg += up(max(-delta, 0))
        absolute += up(abs(delta))
        neighbors = list(derivative_neighbors(i, j))
        phi_lower = sum(r*resolvent(a, b)*sq for a, b, sq in neighbors
                        if a*a+b*b <= SHELL)
        psi_lower = max(Q(0), sum(r*resolvent(a, b)**2*sq
                                  for a, b, sq in neighbors) - Q(1, 16))
        for f, bound in enumerate((phi_lower, psi_lower)):
            weight = r - Q(1, 4) if f == 1 and delta >= 0 else Q(1)
            for k, val in enumerate((1, z, z*z)):
                entry = delta*weight*val
                neutral[f][k] += down(entry)
                if k == 1:
                    cross_upper[f] += up(entry)
            derivative[f] += down(delta*(bound if delta >= 0 else Q(1, 4)))
        ts = chebyshev_basis(r)
        for k in range(5):
            for ell in range(5):
                degree_nine[k][ell] += down(delta*ts[k]*ts[ell])
        polynomial = sum(c*t for c, t in zip((6, -3, 11, -2, 7), ts))
        filter_upper += up(delta*(1-r)*polynomial**2)

    print(f"retained modes {rank}, true unit-energy count "
          f"{sum(i*i+j*j<=D*D for i,j in modes)}, p > {p_lower}")
    for side in (8192, 65536):
        norm = Q(22*D, 7*side)
        require(norm < Q(1, 2), "translated squares do not fit")
        for f, (a, b_low, c) in enumerate(neutral):
            b = max(abs(b_low), abs(cross_upper[f]))
            m_lower = Q(a, 16) - neg*norm**2
            cross_bound = Q(absolute, 2)*norm
            t_lower = derivative[f]
            require(min(a, c, m_lower, t_lower) > 0, "negative diagonal")
            require(a*c > b*b, "neutral determinant")
            require(m_lower*t_lower > cross_bound**2, "charged determinant")
            name = ("phi", "psi")[f]
            print(f"L={side} {name}: neutral entries "
                  f"a>={a}/{DEN}, |b|<={b}/{DEN}, c>={c}/{DEN}; "
                  "both charged determinants positive")

    # Per summand each entry incurs less than 1/DEN error. For the
    # 5-by-5 matrix the unscaled operator norm error is at most 5*rank.
    for i in range(5):
        degree_nine[i][i] -= 5*rank
    require(positive_definite(degree_nine), "degree-nine compression")
    require(filter_upper < -2*DEN, "degree-ten filter")
    print("degree-nine compressed operator is above 1/2")
    print(f"degree-ten signed trace <= {filter_upper}/{DEN} < -2")


if __name__ == "__main__":
    verify()
