"""Floating-point diagnostic of complete hat supports and single-vertex search.

Run with Python 3 on macOS (Accelerate LAPACK). No files are written.
"""

import ctypes as ct
import math
from ctypes.util import find_library


def triangle_star(x, y):
    triangles = set()
    for a in (x - 1, x):
        for b in (y - 1, y):
            lower = ((a, b), (a + 1, b), (a + 1, b + 1))
            upper = ((a, b), (a, b + 1), (a + 1, b + 1))
            for orientation, corners in enumerate((lower, upper)):
                if (x, y) in corners:
                    triangles.add((a, b, orientation))
    return triangles


def padded_square(x, y):
    return {(a, b) for a in range(4*x - 5, 4*x + 5)
                   for b in range(4*y - 5, 4*y + 5)}


def encode_supports(sets):
    cells = {cell: i for i, cell in enumerate(sorted(set.union(*sets)))}
    return [sum(1 << cells[cell] for cell in support) for support in sets]


def mesh_matrices(nodes):
    stiffness, mass = [], []
    for x, y in nodes:
        k_row, m_row = [], []
        for a, b in nodes:
            dx, dy = x - a, y - b
            axial = abs(dx) + abs(dy) == 1
            diagonal_edge = (dx, dy) in ((1, 1), (-1, -1))
            if (dx, dy) == (0, 0):
                k_row.append(4)
                m_row.append(0.5)
            else:
                k_row.append(-1 if axial else 0)
                m_row.append(1 / 12 if axial or diagonal_edge else 0)
        stiffness.append(k_row)
        mass.append(m_row)
    return stiffness, mass


def eigenvalues(solver, stiffness, mass, active):
    n = len(active)
    matrix_type = ct.c_double * (n * n)
    k = matrix_type(*(stiffness[i][j] for j in active for i in active))
    m = matrix_type(*(mass[i][j] for j in active for i in active))
    values = (ct.c_double * n)()
    size = ct.c_int(n)
    lwork = ct.c_int(80 * n)
    work = (ct.c_double * lwork.value)()
    problem = ct.c_int(1)
    info = ct.c_int()
    solver(ct.byref(problem), b'N', b'U', ct.byref(size), k, ct.byref(size),
           m, ct.byref(size), values, work, ct.byref(lwork), ct.byref(info))
    if info.value or values[0] <= 0:
        raise ArithmeticError((active, info.value, values[0]))
    return values


def main():
    nodes = [(x, y) for y in range(4) for x in range(4)]
    solver = ct.CDLL(find_library("Accelerate")).dsygv_
    stiffness, mass = mesh_matrices(nodes)
    triangles = encode_supports([triangle_star(*node) for node in nodes])
    squares = encode_supports([padded_square(*node) for node in nodes])
    total = 1 << len(nodes)
    exact_union = [0] * total
    padded_union = [0] * total
    scores = [0.0] * total
    best_exact = best_padded = 0
    for mask in range(1, total):
        bit = mask & -mask
        vertex = bit.bit_length() - 1
        previous = mask ^ bit
        exact_union[mask] = exact_union[previous] | triangles[vertex]
        padded_union[mask] = padded_union[previous] | squares[vertex]
        area = bin(exact_union[mask]).count("1") / 2
        padded_area = bin(padded_union[mask]).count("1") / 16
        active = [i for i in range(len(nodes)) if mask & (1 << i)]
        spectrum = eigenvalues(solver, stiffness, mass, active)
        best = max(4 * math.pi * rank / value for rank, value
                   in enumerate(spectrum, start=1))
        scores[mask] = best / area
        best_exact = max(best_exact, scores[mask])
        best_padded = max(best_padded, best / padded_area)
    tolerance = 1e-10
    peaks = sum(all(scores[mask ^ (1 << j)] <= scores[mask] + tolerance
                    for j in range(len(nodes))) for mask in range(1, total))
    print(f"Nonempty masks: {total - 1}")
    print(f"Best normalized ratio on triangle supports: {best_exact:.9f}")
    print(f"Best normalized ratio on padded squares: {best_padded:.9f}")
    print(f"Single-flip local maxima, including ties at {tolerance:g}: {peaks}")


if __name__ == "__main__":
    main()
