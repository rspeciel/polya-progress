"""Count square-lattice masks by exact full edge perimeter."""
from collections import Counter


def horizontal_perimeter(row):
    """Count horizontal transitions, including the two exterior edges."""
    return bin((row << 1) ^ row).count("1")


def perimeter_counts(side, cap):
    """Return counts for perimeters 0,...,cap, including the empty mask."""
    states = 1 << side
    polynomials = [[0] * (cap + 1) for _ in range(states)]
    polynomials[0][0] = 1

    for _ in range(side):
        # Apply the Hamming transition kernel as the product of
        # independent 2-by-2 matrices [[1,x],[x,1]] acting on the bits.
        for bit_number in range(side):
            toggle = 1 << bit_number
            for low in range(states):
                if low & toggle:
                    continue
                high = low | toggle
                low_polynomial = polynomials[low]
                high_polynomial = polynomials[high]
                # A downward iteration retains the old values at degree-1.
                for degree in range(cap, 0, -1):
                    low_polynomial[degree] += high_polynomial[degree - 1]
                    high_polynomial[degree] += low_polynomial[degree - 1]
        for row, polynomial in enumerate(polynomials):
            cost = horizontal_perimeter(row)
            if cost:
                if cost > cap:
                    polynomials[row] = [0] * (cap + 1)
                else:
                    polynomials[row] = [0] * cost + polynomial[: cap + 1 - cost]

    counts = [0] * (cap + 1)
    for row, polynomial in enumerate(polynomials):
        bottom_cost = bin(row).count("1")
        for degree in range(bottom_cost, cap + 1):
            counts[degree] += polynomial[degree - bottom_cost]
    return counts


def exhaustive_perimeter(side):
    """Independent direct edge count for a small cross-check."""
    histogram = Counter()
    for mask in range(1 << (side * side)):
        boundary = 0
        for y in range(side):
            for x in range(side):
                if not (mask & (1 << (y * side + x))):
                    continue
                for dx, dy in ((1, 0), (-1, 0), (0, 1), (0, -1)):
                    next_x, next_y = x + dx, y + dy
                    if not (0 <= next_x < side and 0 <= next_y < side):
                        boundary += 1
                    elif not (mask & (1 << (next_y * side + next_x))):
                        boundary += 1
        histogram[boundary] += 1
    return histogram


def verify():
    for side in range(1, 5):
        cap = 4 * side * side
        counts = perimeter_counts(side, cap)
        exhaustive = exhaustive_perimeter(side)
        assert counts == [exhaustive[p] for p in range(cap + 1)]
        assert sum(counts) == 1 << (side * side)
        print(f"exhaustive agreement: side={side}, masks={sum(counts)}")

    for side, cap in ((4, 12), (6, 18), (8, 24), (10, 30), (12, 36), (12, 48)):
        numerator = sum(perimeter_counts(side, cap)) - 1
        denominator = (1 << (side * side)) - 1
        print(f"side={side}, perimeter<={cap}, matching masks={numerator}, "
              f"all masks={denominator}, fraction={numerator / denominator:.6g}")


if __name__ == "__main__":
    verify()
