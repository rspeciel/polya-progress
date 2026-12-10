"""Floating trial search. The mathematical certificate is verify.py."""

from math import ceil, pi, sin


def solve(matrix, rhs):
    rows = [list(row) + [value] for row, value in zip(matrix, rhs)]
    n = len(rhs)
    for i in range(n):
        pivot = max(range(i, n), key=lambda j: abs(rows[j][i]))
        rows[i], rows[pivot] = rows[pivot], rows[i]
        scale = rows[i][i]
        rows[i] = [entry / scale for entry in rows[i]]
        for j in range(n):
            if j != i:
                scale = rows[j][i]
                rows[j] = [v - scale*w for v, w in zip(rows[j], rows[i])]
    return [row[-1] for row in rows]


def area_row(n):
    return 0.9 if n == 0 else -sin(pi*n/10) / (pi*n)


def find(m):
    n = ceil(m/2)
    points = [i + (0 if m % 2 else 0.5) for i in range(n + 4)]
    weights = [1 if p == 0 else 2 for p in points]
    rows = [[area_row(j-p) + (area_row(j+p) if p else 0) for p in points]
            for j in points[:n]]
    low = [row[:n] for row in rows]
    basis = []
    for high in range(4):
        coeffs = solve(low, [-row[n+high] for row in rows])
        basis.append(coeffs + [int(i == high) for i in range(4)])

    def gram(power):
        return [[sum(w*p**power * x*y for w, p, x, y in zip(weights, points, v, z))
                 for z in basis] for v in basis]

    mass, kinetic = gram(0), gram(2)
    x = [1]*4
    for _ in range(60):
        x = solve(kinetic, [sum(v*y for v, y in zip(row, x)) for row in mass])
        scale = max(map(abs, x))
        x = [value/scale for value in x]
    trial = [sum(value*w for value, w in zip(x, col)) for col in zip(*basis)]
    return [round(100000*v) for v in trial]


if __name__ == "__main__":
    for m in range(5, 10):
        print(m, find(m))
