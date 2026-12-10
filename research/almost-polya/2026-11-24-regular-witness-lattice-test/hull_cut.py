"""Exact maximal completion minimizing triangle support area plus weight*perimeter.

maximal_additions(free, is_forced, weight) works on a finite set of optional
integer lattice sites. Outside that set the callback says which sites are
already occupied. Only neighbors of optional sites are queried. The output is
the set to add to the forced sites and the scaled nonconstant part of the
minimum cut. Set site_area=True to use vertex cardinality in place of triangle
support area. Costs use units of 1/(2*weight.denominator).
"""
from collections import deque
from fractions import Fraction
from itertools import product

DIRECTIONS = ((1, 0), (-1, 0), (0, 1), (0, -1))


def neighbors(v):
    x, y = v
    return [(x+dx, y+dy) for dx, dy in DIRECTIONS]


def triangles(v):
    x, y = v
    rim = [(x+1, y), (x+1, y+1), (x, y+1),
           (x-1, y), (x-1, y-1), (x, y-1)]
    return [tuple(sorted((v, rim[k-1], rim[k]))) for k in range(6)]


def maximal_source_cut(capacity, source, sink):
    """Integer FIFO push-relabel followed by reverse residual reachability."""
    residual = [dict(row) for row in capacity]
    n = len(residual)
    order = [list(row) for row in residual]
    height, excess, current = [0]*n, [0]*n, [0]*n
    active = deque()
    height[source] = n

    def push(v, w, amount):
        if w not in (source, sink) and excess[w] == 0 and amount:
            active.append(w)
        excess[v] -= amount
        excess[w] += amount
        residual[v][w] -= amount
        residual[w][v] += amount

    for w in order[source]:
        push(source, w, residual[source][w])
    while active:
        v = active.popleft()
        while excess[v] > 0:
            if current[v] == len(order[v]):
                height[v] = 1 + min(height[w] for w in order[v] if residual[v][w])
                current[v] = 0
                continue
            w = order[v][current[v]]
            if residual[v][w] and height[v] == height[w] + 1:
                push(v, w, min(excess[v], residual[v][w]))
            else:
                current[v] += 1

    reaches_sink = {sink}
    todo = [sink]
    while todo:
        w = todo.pop()
        for v in order[w]:
            if v not in reaches_sink and residual[v][w]:
                reaches_sink.add(v)
                todo.append(v)
    source_side = set(range(n)) - reaches_sink
    cost = sum(c for v in source_side for w, c in capacity[v].items()
               if w in reaches_sink)
    if source not in source_side or cost != excess[sink]:
        raise ArithmeticError("flow and cut do not certify the same optimum")
    return source_side, cost


def maximal_additions(free, is_forced, weight, *, site_area=False):
    weight = Fraction(weight)
    if weight <= 0:
        raise ValueError("positive perimeter weight required")
    free = set(free)
    if any(is_forced(v) for v in free):
        raise ValueError("optional sites and forced sites overlap")
    sites = sorted(free)
    ids = {v: i+2 for i, v in enumerate(sites)}
    source, sink = 0, 1
    unpaid = sorted({t for v in sites for t in triangles(v)
                     if not any(is_forced(w) for w in t)}) if not site_area else []
    capacity = [{} for _ in range(2+len(sites)+len(unpaid))]

    def arc(v, w, amount):
        capacity[v][w] = capacity[v].get(w, 0) + amount
        capacity[w].setdefault(v, 0)

    edge_cost = 2*weight.numerator
    triangle_cost = weight.denominator
    infinity = 1 + 4*len(sites)*edge_cost + len(unpaid)*triangle_cost
    for v in sites:
        if site_area:
            arc(ids[v], sink, 2*triangle_cost)
        for w in neighbors(v):
            if w in free:
                arc(ids[v], ids[w], edge_cost)
            elif is_forced(w):
                arc(source, ids[v], edge_cost)
            else:
                arc(ids[v], sink, edge_cost)
    for node, t in enumerate(unpaid, start=2+len(sites)):
        arc(node, sink, triangle_cost)
        for v in t:
            if v in free:
                arc(ids[v], node, infinity)
    inside, cost = maximal_source_cut(capacity, source, sink)
    return {v for v in sites if ids[v] in inside}, cost


def verify():
    # Independent area implementation scans complete squares, including
    # those outside the enclosing vertex box.
    vertices = list(product(range(3), range(2)))
    masks = [frozenset(v for k, v in enumerate(vertices) if bits & (1 << k))
             for bits in range(1 << len(vertices))]
    area2 = {}
    perimeters = {}
    for mask in masks:
        occupied_triangles = 0
        for x, y in product(range(-1, 3), range(-1, 2)):
            sw, se, nw, ne = (x, y), (x+1, y), (x, y+1), (x+1, y+1)
            occupied_triangles += bool(mask.intersection((sw, se, ne)))
            occupied_triangles += bool(mask.intersection((sw, nw, ne)))
        area2[mask] = occupied_triangles
        perimeters[mask] = sum(w not in mask for v in mask for w in neighbors(v))
    for weight in (Fraction(1, 3), Fraction(2, 3), Fraction(1)):
        costs = {m: area2[m]*weight.denominator + 2*weight.numerator*perimeters[m]
                 for m in masks}
        checked = 0
        for f in masks:
            for u in masks:
                if not f <= u:
                    continue
                family = [j for j in masks if f <= j <= u]
                optimum = min(costs[j] for j in family)
                exhaustive = frozenset.union(*(j for j in family if costs[j] == optimum))
                added, _ = maximal_additions(u-f, f.__contains__, weight)
                if f | added != exhaustive:
                    raise ArithmeticError("maximal minimizer mismatch")
                for j in family:
                    completed = j | added
                    if costs[completed] > costs[j] or perimeters[completed] > perimeters[j]:
                        raise ArithmeticError("family completion failed")
                checked += 1
        print(f"weight {weight}: all {checked} branches of a 3 by 2 box verified")

    weight = Fraction(7,4)
    costs = {m: 4*len(m)+7*perimeters[m] for m in masks}
    for f in masks:
        for u in masks:
            if f <= u:
                family = [j for j in masks if f <= j <= u]
                best = min(costs[j] for j in family)
                largest = frozenset.union(*(j for j in family if costs[j] == best))
                add, _ = maximal_additions(u-f, f.__contains__, weight, site_area=True)
                if f | add != largest or any(costs[j | add] > costs[j] for j in family):
                    raise ArithmeticError("site-weighted branch mismatch")
    for height, expected in ((7,49), (8,0)):
        free = set(product(range(7),range(height)))
        add, _ = maximal_additions(free, lambda v: v not in free, weight, site_area=True)
        if len(add) != expected:
            raise ArithmeticError("site-weighted rectangle fill")
    print("site weight 7/4: 729 branches, 7 by 7 full fill, 7 by 8 no fill verified")

    for weight, side, fill in ((Fraction(2, 3), 4, True), (Fraction(1), 5, True),
                                (Fraction(1), 6, False)):
        free = set(product(range(side), repeat=2))
        added, _ = maximal_additions(free, lambda v: v not in free, weight)
        if added != (free if fill else set()):
            raise ArithmeticError("square hole check failed")
        print(f"weight {weight}: {side} by {side} hole has {len(added)} of "
              f"{side**2} sites filled in the maximal minimizer")


if __name__ == "__main__":
    verify()
