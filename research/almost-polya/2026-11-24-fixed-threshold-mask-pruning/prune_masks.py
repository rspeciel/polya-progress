"""Exact fixed-threshold mask optimization on a square grid."""

import argparse
from fractions import Fraction
from functools import lru_cache
from itertools import combinations_with_replacement
import json


def cardinality(mask):
    return bin(mask).count("1")


def indices(mask):
    while mask:
        bit = mask & -mask
        yield bit.bit_length() - 1
        mask ^= bit


def bareiss_negative_count(matrix):
    """Assumes every leading principal determinant is nonzero."""
    previous = 1
    count = 0
    for k, row_k in enumerate(matrix):
        pivot = row_k[k]
        if pivot == 0:
            raise ArithmeticError("Zero principal determinant")
        count += (pivot > 0) != (previous > 0)
        for i in range(k + 1, len(matrix)):
            row_i = matrix[i]
            for j in range(i, len(matrix)):
                value, remainder = divmod(
                    pivot * row_i[j] - row_i[k] * row_k[j], previous
                )
                if remainder:
                    raise ArithmeticError("Inexact Bareiss division")
                row_i[j] = matrix[j][i] = value
        previous = pivot
    return count


def rational_schur_negative_count(matrix):
    """Separate exact arithmetic implementation for the cross-checks."""
    upper = [
        {j: Fraction(value) for j, value in enumerate(row) if j >= i and value}
        for i, row in enumerate(matrix)
    ]
    count = 0
    for k, row in enumerate(upper):
        pivot = row[k]
        count += pivot < 0
        neighbors = sorted(j for j in row if j > k)
        for offset, i in enumerate(neighbors):
            scaled_entry = row[i] / pivot
            for j in neighbors[offset:]:
                value = upper[i].get(j, 0) - scaled_entry * row[j]
                if value:
                    upper[i][j] = value
                else:
                    upper[i].pop(j, None)
    return count


def graph_matrix(vertices, neighbors, t):
    p, q = t.numerator, t.denominator
    return [
        [
            4 * q - p if i == j else -q if neighbors[i] & (1 << j) else 0
            for j in vertices
        ]
        for i in vertices
    ]


class Search:
    def __init__(self, side, threshold, perimeter_cap=None):
        self.side = side
        self.threshold = threshold
        self.perimeter_cap = perimeter_cap
        self.maximum_cap_size = None if perimeter_cap is None else perimeter_cap**2 // 16
        self.sites = side * side
        self.full = (1 << self.sites) - 1
        self.coords = tuple((i % side, i // side) for i in range(self.sites))
        self.neighbors = tuple(
            sum(
                1 << j
                for j, (u, v) in enumerate(self.coords)
                if abs(u - x) + abs(v - y) == 1
            )
            for x, y in self.coords
        )
        self.best_num = 0
        self.best_den = 1
        self.best_mask = 1 if perimeter_cap is None or perimeter_cap >= 4 else 0
        self.inertia_cache = {0: 0}
        self.checked_branches = set()
        self.nodes = 0
        self.pruned = 0
        self.perimeter_pruned = 0
        self.lines = tuple(
            tuple(1 << (y * side + x) for x in range(side)) for y in range(side)
        ) + tuple(
            tuple(1 << (y * side + x) for y in range(side)) for x in range(side)
        )

    def perimeter(self, mask):
        return sum(4 - cardinality(mask & self.neighbors[i]) for i in indices(mask))

    def admissible(self, mask):
        return self.perimeter_cap is None or self.perimeter(mask) <= self.perimeter_cap

    def minimum_perimeter_bound(self, forced, allowed):
        # Each maximal allowed run meeting the forced set must contain an
        # occupied run and pay for two boundary edges in its direction.
        runs = 0
        for line in self.lines:
            forced_in_run = False
            for bit in line:
                if not allowed & bit:
                    forced_in_run = False
                elif forced & bit and not forced_in_run:
                    runs += 1
                    forced_in_run = True
        return 2 * runs

    def components(self, mask):
        remaining = mask
        while remaining:
            seed = remaining & -remaining
            component = seed
            wave = seed
            while wave:
                reach = 0
                for i in indices(wave):
                    reach |= self.neighbors[i]
                wave = reach & remaining & ~component
                component |= wave
            yield component
            remaining ^= component

    @lru_cache(maxsize=100_000)
    def shapes(self, allowed):
        images = []
        for swap in (False, True):
            for sx in (1, -1):
                for sy in (1, -1):
                    located = tuple(
                        (i, sx * v, sy * u) if swap else (i, sx * u, sy * v)
                        for i in indices(allowed)
                        for u, v in (self.coords[i],)
                    )
                    x0 = min(x for _, x, _ in located)
                    y0 = min(y for _, _, y in located)
                    pattern = tuple(
                        (i, self.side * (y - y0) + x - x0) for i, x, y in located
                    )
                    transformed = sum(1 << j for _, j in pattern)
                    images.append((transformed, pattern))
        smallest = min(key for key, _ in images)
        return smallest, tuple(pattern for key, pattern in images if key == smallest)

    def canonical_pair(self, forced, allowed):
        smallest, patterns = self.shapes(allowed)
        canonical_forced = min(
            sum(1 << j for i, j in pattern if forced & (1 << i))
            for pattern in patterns
        )
        return canonical_forced, smallest

    def count(self, mask):
        if not mask:
            return 0
        shape = self.shapes(mask)[0]
        if shape not in self.inertia_cache:
            self.inertia_cache[shape] = bareiss_negative_count(
                graph_matrix(tuple(indices(shape)), self.neighbors, self.threshold)
            )
        return self.inertia_cache[shape]

    def update(self, mask, count):
        size = cardinality(mask)
        if size and count * self.best_den > self.best_num * size and self.admissible(mask):
            self.best_num = count
            self.best_den = size
            self.best_mask = mask

    def choose_vertex(self, forced, allowed):
        free = allowed & ~forced
        return max(
            indices(free),
            key=lambda i: (
                cardinality(self.neighbors[i] & forced),
                cardinality(self.neighbors[i] & allowed),
                -i,
            ),
        )

    def resolve(self, forced, allowed):
        if not allowed:
            return
        components = tuple(self.components(allowed))
        if len(components) > 1:
            for component in components:
                if (forced & ~component) == 0:
                    self.resolve(forced, component)
            return

        forced, allowed = self.canonical_pair(forced, allowed)
        state = (forced, allowed)
        if state in self.checked_branches:
            return
        self.checked_branches.add(state)
        self.nodes += 1

        if self.perimeter_cap is not None and (
            self.minimum_perimeter_bound(forced, allowed) > self.perimeter_cap
        ):
            self.pruned += 1
            self.perimeter_pruned += 1
            return

        upper = self.count(allowed)
        self.update(allowed, upper)
        if not upper:
            self.pruned += 1
            return
        lower = self.count(forced)
        # A disconnected forced set's average can point to an improving
        # component. Every component used to update must pass the cap.
        if lower * self.best_den > self.best_num * cardinality(forced):
            for component in self.components(forced):
                self.update(component, self.count(component))
        forced_size = cardinality(forced)
        best_branch_size = forced_size + upper - lower
        if self.maximum_cap_size is not None:
            best_branch_size = min(best_branch_size, self.maximum_cap_size)
        best_branch_count = min(upper, lower + best_branch_size - forced_size)
        if best_branch_count * self.best_den <= self.best_num * best_branch_size:
            self.pruned += 1
            return

        bit = 1 << self.choose_vertex(forced, allowed)
        self.resolve(forced, allowed ^ bit)
        self.resolve(forced | bit, allowed)

    def run(self):
        for width in range(1, self.side + 1):
            for height in range(1, width + 1):
                rectangle = sum(
                    1 << (y * self.side + x)
                    for y in range(height)
                    for x in range(width)
                )
                if self.admissible(rectangle):
                    self.update(rectangle, self.count(rectangle))
        if self.best_mask:
            self.resolve(0, self.full)
        result = {
            "best_density": str(Fraction(self.best_num, self.best_den)),
            "witness_sites": [self.coords[i] for i in indices(self.best_mask)],
            "witness_size": cardinality(self.best_mask),
            "witness_count": self.best_num,
            "distinct_connected_branch_states": self.nodes,
            "pruned_connected_branch_states": self.pruned,
            "integer_inertias": len(self.inertia_cache) - 1,
        }
        if self.perimeter_cap is not None:
            result["perimeter_pruned_branch_states"] = self.perimeter_pruned
            result["witness_perimeter"] = self.perimeter(self.best_mask)
        return result


def independent_perimeter(coordinates, vertices):
    # Independent baseline: count exposed unit-cell edges by coordinates.
    sites = {coordinates[i] for i in vertices}
    return sum(
        (x + dx, y + dy) not in sites
        for x, y in sites
        for dx, dy in ((0, 1), (0, -1), (1, 0), (-1, 0))
    )


def exhaustive(search):
    best = Fraction(0)
    checked = 0
    for mask in range(1, search.full + 1):
        vertices = tuple(indices(mask))
        if search.perimeter_cap is not None:
            perimeter = independent_perimeter(search.coords, vertices)
            if perimeter > search.perimeter_cap:
                continue
        matrix = graph_matrix(vertices, search.neighbors, search.threshold)
        count = bareiss_negative_count(matrix)
        best = max(best, Fraction(count, len(vertices)))
        checked += 1
    return {"best_density": str(best), "integer_inertias": checked}


def connected_shape_count(side):
    search = Search(side, Fraction(1, 2))
    return len({
        search.shapes(mask)[0]
        for mask in range(1, search.full + 1)
        if sum(1 for _ in search.components(mask)) == 1
    })


def ferrers_test(side, threshold):
    search = Search(side, threshold)
    center = (side - 1) // 2
    order = sorted(range(side), key=lambda x: (abs(x - center), x < center))
    full_count = rational_schur_negative_count(
        graph_matrix(tuple(indices(search.full)), search.neighbors, threshold)
    )

    best = Fraction(0)
    minimum_ground_size = None
    checks = 0
    for row_lengths in combinations_with_replacement(range(side + 1), side):
        if not any(row_lengths):
            continue
        vertices = tuple(sorted(
            y * side + x
            for y, width in zip(order, reversed(row_lengths))
            for x in order[:width]
        ))
        count = rational_schur_negative_count(
            graph_matrix(vertices, search.neighbors, threshold)
        )
        best = max(best, Fraction(count, len(vertices)))
        if count and (minimum_ground_size is None or len(vertices) < minimum_ground_size):
            minimum_ground_size = len(vertices)
        checks += 1
    return {
        "side": side,
        "threshold": str(threshold),
        "arithmetic": "rational Schur",
        "full_box_count": full_count,
        "nonempty_ferrers_masks": checks,
        "minimum_ground_size": minimum_ground_size,
        "best_ferrers_density": str(best),
    }


def matrix_check():
    # Independent rational congruence for every nonempty 3-by-3 mask.
    search = Search(3, Fraction(7, 4))
    for mask in range(1, search.full + 1):
        matrix = graph_matrix(tuple(indices(mask)), search.neighbors, search.threshold)
        rational_count = rational_schur_negative_count(matrix)
        if bareiss_negative_count(matrix) != rational_count:
            raise ArithmeticError(f"Inertia mismatch on mask {mask}")


def run_case(side, threshold, use_exhaustive=False, perimeter_cap=None):
    search = Search(side, threshold, perimeter_cap)
    result = {
        "side": side,
        "threshold": str(threshold),
        "branch_and_bound": search.run(),
    }
    if perimeter_cap is not None:
        result["perimeter_cap"] = perimeter_cap
    if use_exhaustive:
        result["exhaustive"] = exhaustive(search)
        if result["exhaustive"]["best_density"] != result["branch_and_bound"]["best_density"]:
            raise ArithmeticError("Branch and exhaustive optima disagree.")
    return result


def benchmark():
    matrix_check()
    cases = [
        run_case(4, Fraction(7, 8), True),
        run_case(4, Fraction(7, 4), True),
        run_case(4, Fraction(11, 4), True),
        run_case(6, Fraction(3, 4)),
    ]
    expected = [("1/14", 30), ("1/6", 75), ("3/8", 226), ("1/17", 10780)]
    for case, (density, inertias) in zip(cases, expected):
        branch = case["branch_and_bound"]
        if (branch["best_density"], branch["integer_inertias"]) != (density, inertias):
            raise ArithmeticError(f"Benchmark mismatch for {case['threshold']}.")
    ferrers_cases = [
        ferrers_test(4, Fraction(7, 8)),
        ferrers_test(4, Fraction(7, 4)),
        ferrers_test(4, Fraction(11, 4)),
        ferrers_test(6, Fraction(3, 4)),
    ]
    expected_ferrers = [(1, 69, 14, "1/14"), (1, 69, 6, "1/6"),
                        (3, 69, 3, "1/3"), (1, 923, 17, "1/17")]
    ferrers_keys = ("full_box_count", "nonempty_ferrers_masks",
                    "minimum_ground_size", "best_ferrers_density")
    for case, expected_case in zip(ferrers_cases, expected_ferrers):
        if tuple(case[key] for key in ferrers_keys) != expected_case:
            raise ArithmeticError(f"Ferrers benchmark mismatch for {case['threshold']}.")
    capped_cases = [
        run_case(4, Fraction(11, 4), True, 8),
        run_case(4, Fraction(11, 4), True, 14),
    ]
    for case, evaluations, feasible in zip(capped_cases, (43, 251), (197, 5141)):
        branch = case["branch_and_bound"]
        if (branch["best_density"], branch["integer_inertias"], branch["witness_perimeter"],
                case["exhaustive"]["integer_inertias"]) != ("1/3", evaluations, 8, feasible):
            raise ArithmeticError(f"Capped benchmark mismatch for cap {case['perimeter_cap']}.")
    empty_cap = run_case(1, Fraction(9, 2), True, 3)
    if empty_cap["branch_and_bound"]["witness_size"] != 0:
        raise ArithmeticError("A cap below four has no admissible nonempty mask.")
    symmetry_classes = connected_shape_count(4)
    if symmetry_classes != 1280:
        raise ArithmeticError("Connected symmetry-class count differs from the receipt.")
    return {
        "ferrers_cases": ferrers_cases,
        "perimeter_cap_cases": capped_cases,
        "empty_perimeter_family": empty_cap,
        "rational_congruence_crosscheck": {"side": 3, "threshold": "7/4", "masks": 511},
        "connected_symmetry_classes_in_4x4": symmetry_classes,
        "cases": cases,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--side", type=int, default=4)
    parser.add_argument("--threshold", type=Fraction, default=Fraction(7, 4))
    parser.add_argument("--exhaustive", action="store_true")
    parser.add_argument("--benchmark", action="store_true")
    parser.add_argument("--ferrers", action="store_true")
    parser.add_argument("--perimeter-cap", type=int)
    args = parser.parse_args()
    if args.benchmark:
        print(json.dumps(benchmark(), indent=2))
        return
    if args.side < 1:
        parser.error("The side must be positive.")
    if args.threshold <= 0 or args.threshold.denominator == 1:
        parser.error("The threshold must be positive and nonintegral rational.")
    if args.perimeter_cap is not None and args.perimeter_cap < 0:
        parser.error("The perimeter cap must be nonnegative.")
    if args.ferrers and args.perimeter_cap is not None:
        parser.error("The cap is implemented for branch search only.")
    result = (ferrers_test(args.side, args.threshold) if args.ferrers
              else run_case(args.side, args.threshold, args.exhaustive, args.perimeter_cap))
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
