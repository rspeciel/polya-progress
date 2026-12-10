"""Exact monotonicity of the averaged, square-symmetric clock trial density.

Each of the 100 trials is divided by its own exact squared L2 norm before
averaging the densities. On the folded quadrant the certificate proves
dF/dx >= (9/80) sin(2*pi*x). Interchange of coordinates gives the y bound.
For each individual D4-symmetrized template it also checks a signed
eight-slab lower bound on its derivative and a positive Poisson barrier.
All comparisons, including the affine gradient tests, use integer or rational
arithmetic. The two decimal numbers in the final report are diagnostics.
"""

from fractions import Fraction
from math import gcd
from pathlib import Path
import gzip
import struct
import sys

sys.dont_write_bytecode = True
ARCHIVE_DIR = Path(__file__).resolve().parents[1] / "2026-11-19-square-tiled-group"
sys.path.insert(0, str(ARCHIVE_DIR))
from verify_clock_cell import CERTIFICATE, traces, triangles, vertex

PAIRS = ((0, 0), (1, 1), (2, 2), (0, 1), (0, 2), (1, 2))
SLOPE = Fraction(9, 80)
SLABS = (-11, 12, 23, 31, 26, 7, -14, -14)  # source bounds in hundredths


def average_grams():
    """Integer triangle Gram matrices with a common exact normalization."""
    data = gzip.decompress(CERTIFICATE.read_bytes())
    assert data[:8] == b"ABP1v001"
    n, q = struct.unpack("<2H", data[8:12])
    assert (n, q) == (24, 10)
    mesh = triangles(n)
    decoder = struct.Struct("<" + "i" * (6 * (n * n - 1)))
    assert len(data) == 12 + q * q * decoder.size

    all_grams, masses = [], []
    denominator = 1
    for vector in decoder.iter_unpack(data[12:]):
        values = traces(n, vector)  # integer pairs encoding a+i sqrt(3)b
        grams = []
        mass = 0
        for indices, determinant, _, _ in mesh:
            row = [values[k] for k in indices]
            gram = tuple(
                sum(a * c + 3 * b * d for (a, b), (c, d) in zip(row[i], row[j]))
                for i, j in PAIRS
            )
            grams.append(gram)
            # Coordinates have denominator H=n^3. The exact integrated
            # squared norm of the trial is mass/(24 H^2).
            mass += 2 * determinant * sum(gram)
        assert mass > 0
        all_grams.append(grams)
        masses.append(mass)
        denominator = denominator // gcd(denominator, mass) * mass

    combined = [[0] * 6 for _ in mesh]
    for grams, mass in zip(all_grams, masses):
        weight = denominator // mass
        for total, gram in zip(combined, grams):
            for j, value in enumerate(gram):
                total[j] += weight * value
    return n, q, mesh, combined, denominator, all_grams, masses


def transform(point, symmetry, side):
    x, y = point
    if symmetry & 1:
        x = side - x
    if symmetry & 2:
        y = side - y
    return (y, x) if symmetry & 4 else (x, y)


def subtract(p, q):
    return p[0] - q[0], p[1] - q[1]


def cross(p, q):
    return p[0] * q[1] - p[1] * q[0]


def diagonal_intersection(points):
    a, b, c, d = points
    ac, bd = subtract(c, a), subtract(d, b)
    t = Fraction(cross(subtract(b, a), bd), cross(ac, bd))
    return a[0] + t * ac[0], a[1] + t * ac[1]


def derivative_coefficients(mesh, element, point, direction, sign, n):
    """Linear functional on the six entries of one triangle Gram matrix."""
    indices, determinant, gx, gy = mesh[element]
    dx, dy = subtract(point, vertex(*divmod(indices[0], n + 1), n))
    l1 = Fraction(gx[1] * dx + gy[1] * dy, determinant)
    l2 = Fraction(gx[2] * dx + gy[2] * dy, determinant)
    barycentric = (1 - l1 - l2, l1, l2)
    assert min(barycentric) >= 0
    grad = (gx, gy)[direction]
    return [
        Fraction(sign, determinant)
        * (grad[i] * barycentric[j] + (grad[j] * barycentric[i] if i != j else 0))
        for i, j in PAIRS
    ]


def integer_functional(coefficients):
    """Clear denominators before applying the same derivative to 100 trials."""
    denominator = 1
    for c in coefficients.values():
        denominator = denominator // gcd(denominator, c.denominator) * c.denominator
    terms = [(k, j, int(c * denominator)) for (k, j), c in coefficients.items() if c]
    return terms, denominator


def verify_poisson_barrier():
    """Solve -w''=g with w(0)=w(1/2)=0. Prove w >= b min(x,1/2-x)."""
    step = Fraction(1, 16)
    half = Fraction(1, 2)
    g = [Fraction(value, 100) for value in SLABS]
    # w'(0) = 2 int_0^(1/2) (1/2-x)g(x)dx.
    initial = sum(value * step * (half - (i + half) * step) / half
                  for i, value in enumerate(g))
    slope = initial
    heights = [Fraction(0)]
    for value in g:
        heights.append(heights[-1] + step * slope - value * step**2 / 2)
        slope -= step * value
    assert heights[-1] == 0
    assert initial == Fraction(171, 6400) and slope == Fraction(-69, 6400)
    bound = -slope
    assert all(y >= bound * min(i * step, half - i * step) for i, y in enumerate(heights))
    # The tent is affine on every slab. Where g>=0 its difference from w,
    # in the order w minus tent, is concave, so its minimum is at an endpoint.
    # On the initial convex slab the difference is nondecreasing. On the
    # final two convex slabs its derivative is nondecreasing up to zero.
    assert initial >= bound and g[0] < 0 and min(g[1:6]) >= 0
    assert g[6] < 0 and g[7] < 0
    return bound


def verify():
    n, q, mesh, grams, denominator, all_grams, masses = average_grams()
    side = n**3
    # 24 H^2 from mass, 2 H from differentiating in physical coordinates,
    # and the equal weights of 8 symmetries and q^2 normalized trials.
    normalization = Fraction(48 * side**3, 8 * q * q * denominator)
    samples = zeros = 0
    smallest_positive = smallest_ratio = None
    for i in range(n // 2):
        for j in range(n // 2):
            indices = ((i, j), (i + 1, j), (i + 1, j + 1), (i, j + 1))
            corners = tuple(vertex(*ij, n) for ij in indices)
            center = diagonal_intersection(corners)
            # Each symmetry preserves the graded quadrilateral but can swap
            # its triangulating diagonal. Both diagonals give four sectors.
            for edge in range(4):
                sector = (corners[edge], corners[(edge + 1) % 4], center)
                interior = tuple(Fraction(sum(z[d] for z in sector), 3) for d in (0, 1))
                coefficients = [{} for _ in sector]
                x = [Fraction(z[0], side) for z in sector]
                # Compare the entire triangle with every slab it touches.
                slab_bound = max(
                    g for k, g in enumerate(SLABS)
                    if min(x) <= Fraction(k + 1, 16) and max(x) >= Fraction(k, 16)
                )
                for symmetry in range(8):
                    cell = [transform(ij, symmetry, n) for ij in indices]
                    a = min(ij[0] for ij in cell)
                    b = min(ij[1] for ij in cell)
                    lower_left = vertex(a, b, n)
                    diagonal = subtract(vertex(a + 1, b + 1, n), lower_left)
                    sample = transform(interior, symmetry, side)
                    orientation = cross(diagonal, subtract(sample, lower_left))
                    assert orientation != 0
                    element = 2 * (a * n + b) + int(orientation > 0)
                    direction = int(bool(symmetry & 4))
                    sign = -1 if symmetry & 1 else 1
                    for functional, point in zip(coefficients, sector):
                        transformed = transform(point, symmetry, side)
                        weights = derivative_coefficients(
                            mesh, element, transformed, direction, sign, n
                        )
                        for j0, weight in enumerate(weights):
                            key = (element, j0)
                            functional[key] = functional.get(key, 0) + weight
                slopes = []
                for functional in coefficients:
                    terms, denom = integer_functional(functional)
                    value = sum(c * grams[k][j0] for k, j0, c in terms)
                    slopes.append(normalization * Fraction(value, denom))
                    for trial, mass in zip(all_grams, masses):
                        value = sum(c * trial[k][j0] for k, j0, c in terms)
                        # The 8-symmetry mean contributes 48 H^3 / 8.
                        assert 100 * 6 * side**3 * value >= slab_bound * denom * mass
                samples += len(slopes)
                assert min(slopes) >= 0
                for point, slope in zip(sector, slopes):
                    if slope == 0:
                        zeros += 1
                        assert point == (0, 0)
                    elif smallest_positive is None or slope < smallest_positive:
                        smallest_positive = slope

                # The sine is bounded above by EACH of three affine functions
                # on [0,1/2] (use 2*pi < 44/7). Select one function for the
                # whole sector. F_x is affine on this very same sector.
                envelopes = (
                    [Fraction(1) for _ in x],
                    [Fraction(44, 7) * u for u in x],
                    [Fraction(44, 7) * (Fraction(1, 2) - u) for u in x],
                )
                ratio = max(
                    min(v / b for v, b in zip(slopes, envelope) if b > 0)
                    for envelope in envelopes
                )
                assert ratio >= SLOPE
                if smallest_ratio is None or ratio < smallest_ratio:
                    smallest_ratio = ratio

    assert samples == 1728 and zeros == 2
    assert smallest_positive > Fraction(2, 25)
    print(f"{samples} affine vertex tests, {zeros} zero slopes, all at the corner.")
    print(f"Certified dF/dx >= {SLOPE} sin(2*pi*x) on the folded quadrant.")
    print(f"Smallest positive slope {float(smallest_positive):.12f}")
    print(f"Minimum certified envelope ratio {float(smallest_ratio):.12f}")
    barrier = verify_poisson_barrier()
    print(f"{samples*q*q} individual D4-template slab inequalities passed.")
    print(f"Common Poisson derivative barrier w(x) >= {barrier} min(x,1/2-x).")


if __name__ == "__main__":
    verify()
