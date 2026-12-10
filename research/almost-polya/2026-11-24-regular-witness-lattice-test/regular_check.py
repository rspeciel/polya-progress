"""Exact scalar checks for the regular-witness lattice reduction."""
from fractions import Fraction as F
from math import ceil, factorial


def case(mesh_denominator, side, perimeter_multiplier):
    h = F(1, mesh_denominator)
    s, b = F(1, 2000), F(16, 25)
    energy = (1 + s) / (1 - F(3, 8) * h * h * (1 + s))
    site_area = 1 + F(71, 100) * h + h * h / 12
    edge_length = F(142, 100) + h / 3 + 4 * site_area / side
    area = site_area + h * edge_length / 2
    loss = 25 * (1 + s + b) / side
    beta = F(9901, 10000)
    gap = (1 - loss) / energy - beta * area - (1 - beta) * edge_length / perimeter_multiplier
    assert gap > 0
    m = side * mesh_denominator
    cap = ceil(perimeter_multiplier * (side + 2 * h) ** 2 / h)
    print(f"side={m} cap={cap} threshold={h*h*energy} beta={beta} gap={gap}")
    return m, cap


def check_completions(side):
    """Independently enumerate triangle supports, edges and completions."""
    sites = [(x, y) for x in range(side) for y in range(side)]
    index = {z: 1 << i for i, z in enumerate(sites)}
    triangles = []
    for x in range(-1, side):
        for y in range(-1, side):
            sw, se, nw, ne = (x, y), (x+1, y), (x, y+1), (x+1, y+1)
            triangles.extend([(sw, se, ne), (sw, nw, ne)])
    stars = [sum(1 << j for j, tr in enumerate(triangles) if z in tr) for z in sites]
    adjacency = [sum(index.get((x+dx, y+dy), 0) for dx, dy in
                     ((1,0), (-1,0), (0,1), (0,-1))) for x, y in sites]
    total = 1 << len(sites)
    supports, perimeters = [0]*total, [0]*total
    for mask in range(1, total):
        low = mask & -mask
        i, remaining = low.bit_length()-1, mask ^ low
        supports[mask] = supports[remaining] | stars[i]
        perimeters[mask] = perimeters[remaining]+4-2*bin(remaining & adjacency[i]).count("1")
    assert bin(supports[-1]).count("1") == 2*(side**2 + 2*side)
    for mask, support in enumerate(supports):
        greatest = sum(1 << i for i, star in enumerate(stars) if not star & ~support)
        assert greatest & mask == mask
        assert supports[greatest] == support and perimeters[greatest] <= perimeters[mask]
        assert bin(support).count("1") <= 2 * bin(mask).count("1") + perimeters[mask]
    print(f"support area and completion checked on all {total} masks of side {side}")


def weighted_case(mesh_denominator, side, weight, gap_floor):
    h = F(1, mesh_denominator)
    s, b, beta = F(1, 2000), F(16, 25), F(9901, 10000)
    energy = (1 + s) / (1 - F(3, 8) * h * h * (1 + s))
    site_area = 1 + F(637, 1000) * h + h * h / 12
    perimeter = F(1274, 1000) + h / 3 + 4 * site_area / side
    area = site_area + h * perimeter / 2
    loss = 25 * (1 + s + b) / side
    gap = (1 - loss) / energy - beta * (area + weight*h*perimeter)
    assert gap > gap_floor
    m = side * mesh_denominator
    cap = ceil((1-beta) * (m+2)**2 / (beta*weight))
    print(f"weighted: side={m} weight={weight} cap={cap} threshold={h*h*energy} gap={gap}")
    return m, cap


def main():
    # sqrt(b)*w <= log(2 sqrt(b/s) + sqrt(4b/s+16/pi^2)).
    # The logarithm's argument is below 144 by bounding each summand by 72.
    assert 4*F(16, 25)*2000 + F(16, 9) < 72**2
    assert sum(F(5)**j / factorial(j) for j in range(11)) > 144
    m, cap = case(320, 9000, 32)
    case(400, 10000, 10)
    edges = 2 * m * (m + 1)
    assert 2*cap < edges and 3*edges < 64*cap
    assert 6*cap + (cap+1).bit_length() < 5*10**12
    holes = 10**11
    assert ((m-2)//3)**2 >= 2*holes
    assert 4*m + 4*holes <= cap
    print("raw family has at least 2^(10^11) and fewer than 2^(5*10^12) masks")
    full_area = m*m + 2*m
    threshold = F(9901, 9900)
    assert F((m+1)**2, full_area) < threshold
    blocks = 5*10**10
    assert ((m-4)//5)**2 >= 2*blocks and 4*m+12*blocks <= cap
    assert F((m+1)**2, full_area-4*blocks) > threshold
    print("completed family has at least 2^(5*10^10) distinct perforated supports")
    assert 4/F(314,100) < F(1274,1000)
    m1, cap1 = weighted_case(400, 10000, F(2,3), F(38,10**6))
    m2, cap2 = weighted_case(525, 9000, F(1), F(35,10**6))
    for weight, max_perimeter in [(F(2,3),18), (F(1),22)]:
        for perimeter in range(4, max_perimeter+1, 2):
            assert (perimeter-4)**2//16 <= weight*perimeter
    stable_holes = 5*10**9
    assert ((m2-7)//8)**2 >= 2*stable_holes
    assert 4*m2 + 24*stable_holes <= cap2
    assert F((m2+1)**2, m2*m2 + 6*m2 - stable_holes) > threshold
    assert cap1//20 == 11_998_800_000 and cap2//24 == 9_301_412_088
    print("weighted hole perimeter cutoffs and 2^(5*10^9) stable masks checked")
    check_completions(4)


if __name__ == "__main__":
    main()
