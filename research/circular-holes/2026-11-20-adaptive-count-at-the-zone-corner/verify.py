"""Exact upper areas for the twist-adaptive equilibrium-charge corner test."""

from fractions import Fraction as F


GRID = 240
ENERGY = 2 * GRID**2
PI_LO, PI_HI = F(314159, 100000), F(355, 113)

# (left area endpoint, right area endpoint, upper bound for tau).
STEPS = (
    (F(13, 50), F(35, 100), F(760, 10000)),
    (F(35, 100), F(39, 100), F(942, 10000)),
    (F(39, 100), F(415, 1000), F(1070, 10000)),
    (F(415, 1000), F(425, 1000), F(1124, 10000)),
    (F(425, 1000), F(434, 1000), F(1175, 10000)),
    (F(434, 1000), F(44, 100), F(1209, 10000)),
)


def square_min(left):
    if left <= 0 <= left + 1:
        return 0
    return min(left**2, (left + 1)**2)


def check_step(left, right, tau):
    # For these right endpoints, torsion <= a^3/12 + 1/(24*pi^3).
    tor = right**3 / 12 + 1 / (24 * PI_LO**3)
    et = 2 * PI_HI**2 * tor
    assert et / (1 + et / right) < tau
    p, q = tau.numerator, tau.denominator
    single_den = q - p
    double_den = (q - p)**2 - 9 * p**2
    labels = []
    for i in range(-3, 4):
        for j in range(-3, 4):
            if 0 < i*i + j*j < 16:
                b0 = 1 + 2 * (i*i + j*j)
                b1 = 1 + 2 * ((i+1)**2 + j*j)
                labels.append((i, j, b0, b1))
    singletons = doubles = 0
    for ix in range(GRID):
        for iy in range(ix + 1):
            d0 = ENERGY - ix**2 - iy**2
            # The second momentum is (x-2,y).
            d1 = ENERGY - (2 * GRID - ix - 1)**2 - iy**2
            single_possible = (2 * GRID - ix)**2 + (iy+1)**2 >= ENERGY
            double_possible = d1 >= 0
            bnd0 = p*d0
            v0 = p * (single_den*d0 + 3*p*d1)
            v1 = p * (3*p*d0 + single_den*d1)
            single_bad = second_bad = False
            double_bad = 0
            for i, j, b0, b1 in labels:
                diagonal = (square_min(ix + 2*GRID*i)
                            + square_min(iy + 2*GRID*j) - ENERGY)
                if single_possible and diagonal * single_den <= bnd0 * b0:
                    single_bad = True
                if not double_possible or (i, j) == (-1, 0):
                    continue
                if diagonal * double_den <= v0*b0 + v1*b1:
                    double_bad += 1
                if diagonal * single_den <= p*d1*b1:
                    second_bad = True
            count = int(single_bad or double_bad >= 1)
            if double_bad >= 2 and second_bad:
                count = 2
            singletons += count == 1
            doubles += count == 2
    # Upper half of each diagonal square was deliberately counted in full.
    weighted = singletons + 2*doubles
    upper = F(4*weighted, GRID**2) / PI_LO
    print(left, right, tau, singletons, doubles, weighted, flush=True)
    assert upper < left


if __name__ == "__main__":
    for step in STEPS:
        check_step(*step)
