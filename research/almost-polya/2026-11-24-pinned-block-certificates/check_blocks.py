"""Exact bounds for the pinned-block counting certificate (Python 3)."""

from fractions import Fraction as F


def main():
    q = 11
    eta = F(1, 2**q)
    h = F(1, 2**20)
    d = (1 - eta) / h
    micro, macro = 2**17, 2**32
    side = 240 * macro
    perimeter_cap = 291833255853608140800
    assert d == 1048064
    target = F(100, 99) - 13 * eta

    # The dyadic shell [2^i,2^{i+1}) contributes at most 1 to H.
    # Sum 1/r^2 <= 2 by the decreasing integral test.
    pin_cost = (F(1, 4) + 2 * 17 + 2) * (micro / d)**2
    assert pin_cost < F(57, 100)
    tau = 1 / d**2
    c = 1 / (1 - tau / 4)  # rational majorant for kappa >= 1
    dense_cap = c + 8 * c * d / macro + 4 * F(22, 7) * (d / macro)**2
    assert dense_cap < F(1001955, 1000000)
    assert dense_cap / F(999, 1000) < F(100296, 100000) < target

    macros_each = 240**2 // 2
    micros_per_macro = (macro // micro)**2
    pairs = 2**46
    assert (macro // 4 - 2)**2 >= pairs
    assert 1000 * pairs < macro**2
    bits = macros_each * pairs
    full = side**2
    size = full - macros_each * (pairs + micros_per_macro * (micro // 2)**2)
    boundary = 4 * side + macros_each * (4 * pairs + micros_per_macro * 2 * micro)
    assert bits > 2 * 10**18
    assert boundary < 17 * 10**18 < perimeter_cap
    assert F(87, 100) < F(size, full) < F(7, 8)
    assert full / F(size) > F(8, 7) > target
    triangle_area = full + 2 * side - macros_each * micros_per_macro * (micro // 2 - 1)**2
    assert F(triangle_area, full) > F(7, 8)

    new_side, new_micro, new_macro = 2880000, 64, 14400
    new_t = F(16008, 1638393997)
    assert new_t > F(1, 321**2)
    assert new_t * new_micro**2 * (F(1, 4) + 12 + 2) < F(58, 100)
    new_c = 1 / (1 - new_t / 4)
    norm_cap = new_c + 8 * new_c * 321 / new_macro + 4 * F(22, 7) * F(321, new_macro)**2
    assert norm_cap < F(1185, 1000)
    new_pairs = 2750000
    assert (new_macro // 8 - 2)**2 >= new_pairs
    new_macros_each = (new_side // new_macro)**2 // 2
    assert new_macros_each == 20000
    geometry_bits = new_macros_each * new_pairs
    assert geometry_bits == 55000000000
    new_material = F(7, 4) * new_macro**2 - 9 * new_pairs
    assert new_material > F(163, 100) * new_macro**2
    assert norm_cap * new_macro**2 / new_material < F(73, 100)
    new_boundary = 4 * new_side + new_macros_each * ((new_macro // new_micro)**2 * 128 + 12 * new_pairs)
    assert new_boundary == 789611520000 < 829441152001
    print("first regular-witness row: number of independent support choices", geometry_bits)
    print("first regular-witness row: perimeter", new_boundary, "common score < 0.73")

    width = 16 * micro
    # In a stripe, floor-rectangle frequencies have first energy >=8/(L+1)^2.
    assert 8 * d**2 > (width + 1)**2
    assert 9 * F(99, 100)**2 * d**2 > 2 * (width + 1)**2
    assert F(22, 7) / (2 * (width + 1)) < F(1, 5)
    # In a half-full block with side >=2L, the vacancy-fraction gap is <=tau.
    assert F(22, 7)**2 * d**2 < 8 * width**2
    # For full blocks of side <=L, a counted constant pays twice the Weyl budget.
    assert width**2 < 6 * d**2  # 6 < 2*pi
    # For larger blocks at least one half of all micros are unpinned.
    assert micro**2 < 6 * d**2
    print("microblock t times Poincare constant <=", pin_cost)
    print("macroblock normalized Neumann bound <", "1.001955")
    print("mixed-family independent binary choices", bits)
    print("mixed-family cardinality of each mask", size)
    print("mixed-family boundary edges per mask", boundary)
    print("published perimeter cap", perimeter_cap)
    print("target", target)
    print("stripe eigenvalue and all dyadic obstruction comparisons passed")


if __name__ == "__main__":
    main()
