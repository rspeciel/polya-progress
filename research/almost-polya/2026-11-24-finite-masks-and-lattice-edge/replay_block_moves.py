"""Replay the reported 4-by-4 mask and block-move diagnostics.

Run with Python 3 on macOS. This script assembles the finite elements
directly and uses Accelerate LAPACK for double-precision eigenvalues.
"""

import ctypes
import math
from ctypes.util import find_library
from itertools import product


SIDE = 4
TOLERANCE = 1e-10


def assemble_mesh(nodes):
    """Assemble full incident triangles, including those beyond the box."""
    index = {node: i for i, node in enumerate(nodes)}
    stiffness = [[0] * len(nodes) for _ in nodes]  # units of 1/2
    mass = [[0] * len(nodes) for _ in nodes]       # units of 1/24
    local_stiffness = ((2, -1, -1), (-1, 1, 0), (-1, 0, 1))
    stars = [0] * len(nodes)
    blocks = []
    triangle_bit = 1
    for y in range(-1, SIDE):
        for x in range(-1, SIDE):
            sw, ne = (x, y), (x + 1, y + 1)
            for corner in ((x + 1, y), (x, y + 1)):
                # The right angle is at corner, opposite the SW--NE diagonal.
                vertices = [(i, index[v]) for i, v in enumerate((corner, sw, ne))
                            if v in index]
                if len(vertices) == 3:
                    blocks.append(sum(1 << z for _, z in vertices))
                for i, z in vertices:
                    stars[z] |= triangle_bit
                    for j, w in vertices:
                        stiffness[z][w] += local_stiffness[i][j]
                        mass[z][w] += 2 if i == j else 1
                triangle_bit <<= 1
    return stars, blocks, stiffness, mass


def padded_stars(nodes):
    # In quarter-grid units each padded square covers 10 by 10 cells.
    width = 4 * (SIDE - 1) + 10
    return [sum(1 << (row * width + col)
                for row in range(4 * y, 4 * y + 10)
                for col in range(4 * x, 4 * x + 10)) for x, y in nodes]


def ritz_values(solve, stiffness, mass, active):
    n = len(active)
    matrix = ctypes.c_double * (n * n)
    k = matrix(*(stiffness[i][j] / 2 for j in active for i in active))
    m = matrix(*(mass[i][j] / 24 for j in active for i in active))
    values = (ctypes.c_double * n)()
    work = (ctypes.c_double * (3 * n))()
    integer = ctypes.c_int
    size, problem, lwork, info = integer(n), integer(1), integer(len(work)), integer(0)
    ref = ctypes.byref
    solve(ref(problem), b"N", b"U", ref(size), k, ref(size), m, ref(size),
          values, work, ref(lwork), ref(info))
    if info.value or values[0] <= 0:
        raise ArithmeticError((active, info.value, values[0]))
    return values


def count_improvements(scores, vertex_bits, triangles):
    move_names = (
        "delete an active triangle",
        "exchange an active and an inactive vertex",
        "delete a triangle and insert a vertex",
        "delete a vertex and insert a triangle",
        "exchange an active and an inactive triangle",
    )
    counts = dict.fromkeys(("one-vertex maxima", *move_names, "any block move"), 0)
    for mask in range(1, len(scores)):
        threshold = scores[mask] + TOLERANCE
        if any(scores[mask ^ bit] > threshold for bit in vertex_bits):
            continue
        counts["one-vertex maxima"] += 1

        active_vertices = [bit for bit in vertex_bits if mask & bit]
        inactive_vertices = [bit for bit in vertex_bits if not (mask & bit)]
        active_triangles = [block for block in triangles if (mask & block) == block]
        inactive_triangles = [block for block in triangles if not (mask & block)]
        move_blocks = (
            (active_triangles, (0,)),
            (active_vertices, inactive_vertices),
            (active_triangles, inactive_vertices),
            (active_vertices, inactive_triangles),
            (active_triangles, inactive_triangles),
        )
        improvements = [
            any(scores[mask ^ deleted ^ inserted] > threshold
                for deleted, inserted in product(deletions, insertions))
            for deletions, insertions in move_blocks
        ]
        for name, improved in zip(move_names, improvements):
            counts[name] += improved
        counts["any block move"] += any(improvements)
    return counts


def main():
    nodes = [(x, y) for y in range(SIDE) for x in range(SIDE)]
    vertex_bits = [1 << index for index in range(len(nodes))]
    triangles, blocks, stiffness, mass = assemble_mesh(nodes)
    squares = padded_stars(nodes)
    solve = ctypes.CDLL(find_library("Accelerate")).dsygv_

    mask_count = 1 << len(nodes)
    triangle_unions = [0] * mask_count
    square_unions = [0] * mask_count
    scores = [0.0] * mask_count
    ranks = [0] * mask_count
    best_padded = 0.0
    for mask in range(1, mask_count):
        first_bit = mask & -mask
        first_index = first_bit.bit_length() - 1
        rest = mask ^ first_bit
        triangle_unions[mask] = triangle_unions[rest] | triangles[first_index]
        square_unions[mask] = square_unions[rest] | squares[first_index]
        triangle_area = bin(triangle_unions[mask]).count("1") / 2
        padded_area = bin(square_unions[mask]).count("1") / 16

        active = [index for index, bit in enumerate(vertex_bits) if mask & bit]
        eigenvalues = ritz_values(solve, stiffness, mass, active)
        numerator, ranks[mask] = max(
            (4 * math.pi * rank / value, rank)
            for rank, value in enumerate(eigenvalues, start=1)
        )
        scores[mask] = numerator / triangle_area
        best_padded = max(best_padded, numerator / padded_area)

    best_triangle = max(scores)
    maximizers = set()
    for mask, score in enumerate(scores):
        if score >= best_triangle - TOLERANCE:
            omitted = tuple(node for node, bit in zip(nodes, vertex_bits)
                            if not (mask & bit))
            area = bin(triangle_unions[mask]).count("1") / 2
            maximizers.add((omitted, area, ranks[mask]))

    print(f"Nonempty masks: {mask_count - 1}")
    print(f"Best triangle-support score: {best_triangle:.9f}")
    print(f"Best padded-square score: {best_padded:.9f}")
    for omitted, area, rank in sorted(maximizers):
        print(f"Maximizer omitting {omitted}: area {area}, rank {rank}")
    counts = count_improvements(scores, vertex_bits, blocks)
    for name, count in counts.items():
        print(f"{name}: {count}")

    if (f"{best_triangle:.9f}", f"{best_padded:.9f}") != (
        "0.641618216", "0.493552474"
    ):
        raise RuntimeError("The rounded maximum scores differ from the report.")
    if maximizers != {(((0, 3),), 22.5, 3), (((3, 0),), 22.5, 3)}:
        raise RuntimeError("The maximizing masks differ from the report.")
    if tuple(counts.values()) != (1450, 122, 521, 230, 737, 207, 934):
        raise RuntimeError("The block-move counts differ from the report.")


if __name__ == "__main__":
    main()
