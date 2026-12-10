"""Diagnostic only. Midpoint integration of side-eight capped Bloch counts."""
import argparse
import math

import numpy as np


def disk_factor(x):
    """Evaluate 2 J_1(x)/x by its power series on the bounded input range."""
    term = 1.0
    terms = [term]
    for k in range(1, 55):
        term *= -(x * x) / (4 * k * (k + 1))
        terms.append(term)
    return math.fsum(terms)


def moments(shape, a, dx, dy):
    if shape == "band":
        return a * np.sinc(a * dx) * (dy == 0)
    area = a if shape == "disk" else 1 - a
    if area > math.pi / 4:
        return None
    x = 2 * math.sqrt(math.pi * area) * np.hypot(dx, dy)
    coeff = area * np.vectorize(disk_factor)(x)
    return coeff if shape == "disk" else np.eye(len(dx)) - coeff


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--grid", type=int, default=64)
    parser.add_argument("--scan", action="store_true", help="scan fractions 25/200 through 195/200")
    args = parser.parse_args()
    n = args.grid
    cap, energy = 12 / 5, 9999 / 10000
    labels = np.array([(i, j) for i in range(-2, 2) for j in range(-2, 2)])
    diff = labels[:, None] - labels
    x, y = np.meshgrid((np.arange(n) + 0.5) / (2 * n),
                       (np.arange(n) + 0.5) / (2 * n))
    shifts = np.stack((x.ravel(), y.ravel()), axis=1)
    freqs = (math.pi / 4) * (shifts[:, None] + labels)
    roots = np.sqrt(np.maximum(0, cap - (freqs**2).sum(axis=2)))
    print("shape area ratio_to_area_budget")
    fractions = (0.15, 0.18, 0.25, 0.35, 0.50, 0.65, 0.75, 0.85, 0.95, 0.99, 1.0)
    if args.scan:
        fractions = [i/200 for i in range(25,196)]
    for a in fractions:
        for shape in ("band", "disk", "hole"):
            matrix = moments(shape, a, diff[:, :, 0], diff[:, :, 1])
            if matrix is None:
                continue
            count = 0
            for offset in range(0, len(roots), 512):
                r = roots[offset:offset + 512]
                vals = np.linalg.eigvalsh(r[:, :, None] * matrix * r[:, None, :])
                count += np.count_nonzero(vals >= cap - energy)
            print(f"{shape:4s} {a:.3f} {4 * math.pi * count / (64 * a * n*n):.8f}")


if __name__ == "__main__":
    main()
