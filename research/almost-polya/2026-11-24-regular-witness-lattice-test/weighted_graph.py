"""Exact small-box optimizer for N_t(J)/(|J|+7P(J)/4).

Run with --benchmark for the checked examples, or --side M --threshold p/q.
The unweighted search supplies the fixed-threshold inertia and square symmetries.
"""
import argparse
from fractions import Fraction
import importlib.util
from pathlib import Path

from hull_cut import maximal_additions

BASE = (Path(__file__).resolve().parents[1] /
        '2026-11-24-fixed-threshold-mask-pruning' / 'prune_masks.py')
spec = importlib.util.spec_from_file_location("fixed_threshold_search", BASE)
base = importlib.util.module_from_spec(spec)
spec.loader.exec_module(base)


def optimize(side, t, cross_check=False):
    search = base.Search(side, t)
    weight = Fraction(7,4)
    rank = search.count
    best = Fraction(0)
    witness = 1
    visited = set()
    forced_by_cut = 0

    def cost(mask):
        return base.cardinality(mask)+weight*search.perimeter(mask)

    def consider(mask):
        nonlocal best, witness
        if mask:
            density = rank(mask)/cost(mask)
            if density > best:
                best, witness = density, mask

    def visit(f, u):
        nonlocal forced_by_cut
        if not u:
            return
        components = list(search.components(u))
        if len(components) > 1:
            for comp in components:
                if not (f & ~comp):
                    visit(f, comp)
            return
        f, u = search.canonical_pair(f, u)
        if (f,u) in visited:
            return
        visited.add((f,u))
        b = rank(u)
        consider(u)
        if not b:
            return
        forced_sites = {search.coords[i] for i in base.indices(f)}
        free_sites = [search.coords[i] for i in base.indices(u ^ f)]
        add, _ = maximal_additions(free_sites, forced_sites.__contains__, weight,
                                   site_area=True)
        if add:
            forced_by_cut += 1
            f |= sum(1 << (y*side+x) for x,y in add)
        consider(f)
        if f == u:
            return
        f_size = base.cardinality(f)
        a = rank(f)
        # Any completion with n levels needs at least |F|+n-a sites.
        p_lower = search.minimum_perimeter_bound(f,u)
        den = max(cost(f), f_size+b-a+weight*p_lower)
        if b <= best*den:
            return
        bit = 1 << search.choose_vertex(f,u)
        visit(f, u ^ bit)
        visit(f | bit, u)

    visit(0,search.full)
    inertias = len(search.inertia_cache)-1
    if cross_check:
        expected = Fraction(0)
        for mask in range(1,search.full+1):
            vertices = tuple(base.indices(mask))
            perimeter = base.independent_perimeter(search.coords, vertices)
            value = Fraction(4*rank(mask),4*len(vertices)+7*perimeter)
            expected = max(expected,value)
        if expected != best:
            raise ArithmeticError("exhaustive weighted optimum differs")
    print(f"side={side} t={t} density={best} rank={rank(witness)} "
          f"sites={base.cardinality(witness)} perimeter={search.perimeter(witness)} "
          f"branches={len(visited)} branches_with_forced_additions={forced_by_cut} "
          f"distinct_nonempty_inertias={inertias} "
          f"exhaustive_cross_check={cross_check}")
    return best


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--benchmark', action='store_true')
    parser.add_argument('--side', type=int)
    parser.add_argument('--threshold', type=Fraction)
    args = parser.parse_args()
    if args.benchmark:
        for t in (Fraction(7,8),Fraction(7,4),Fraction(11,4)):
            optimize(4,t,True)
        optimize(6,Fraction(3,4))
    elif (args.side is None or args.side < 1 or args.threshold is None
          or args.threshold <= 0 or args.threshold.denominator == 1):
        parser.error('provide a positive side and a positive nonintegral rational threshold')
    else:
        optimize(args.side,args.threshold)
