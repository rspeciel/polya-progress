"""Exact rational bounds for the first overlapping free-energy bands."""
from fractions import Fraction
from math import factorial, isqrt


UNIT = 10**8


def ceil_div(a, b):
    return -((-a) // b)


def down(x):
    return x.numerator * UNIT // x.denominator


def up(x):
    return ceil_div(x.numerator * UNIT, x.denominator)


def sqrt_up(n):
    k = isqrt(n)
    return k + (k*k < n)


def sector_check():
    e = Fraction(13, 50)
    positive = Fraction(6, 7)
    highest = 0
    for j in range(500):
        lower = 2 * e**2 * j / 500
        upper = 2 * e**2 * (j + 1) / 500
        total = 2 * e - lower
        terms = []
        for s, z, cap in [(1, positive, 2 * upper), (1, 1-positive, 2 * upper), (2, 1, total)]:
            denom = s - upper - 4*s*z*(e-lower)/(s-upper)
            assert denom > 0
            terms.append((1/denom, cap))
        value = 0
        for coefficient, cap in sorted(terms, reverse=True):
            used = min(total, cap)
            total -= used
            value += coefficient * used
        highest = max(highest, value)
        assert value < Fraction(24, 25)
    return highest


def trig_sum(x, order, start):
    return sum((-1)**j * x**(2*j+start) / factorial(2*j+start) for j in range(order))


def directions(count):
    # Alternating Taylor sums through seven or eight terms, monotonicity
    # of sin and cos on [0,pi/4], and Archimedean bounds from Machin.
    pi_lo = Fraction(333, 106)
    pi_hi = Fraction(355, 113)
    endpoints = []
    for j in range(count+1):
        xlo = pi_lo*j/(4*count)
        xhi = pi_hi*j/(4*count)
        endpoints.append((down(trig_sum(xhi, 8, 0)), up(trig_sum(xlo, 7, 0)),
                          down(trig_sum(xlo, 8, 1)), up(trig_sum(xhi, 7, 1))))
    answer = []
    for left, right in zip(endpoints, endpoints[1:]):
        cl, cu, sl, su = right[0], left[1], left[2], right[3]
        answer.append(((1,cl,cu),(1,sl,su),(2,cl+sl,cu+su),
                       (2,max(0,cl-su),cu-sl),(4,2*cl,2*cu),(4,2*sl,2*su)))
    return answer


def certified_cells(el, eu, hl, hu, angular_data, depth_steps):
    unit = UNIT
    # Sinc upper bound: sin(pi h)/(pi h) <= 1 - (49/30)h^2 + (5/6)h^4.
    amp = ceil_div(30*unit**4 - 49*hl**2*unit**2 + 25*hl**4, 30*unit**3)
    pair_cap = ceil_div(2 * hu * amp**2, unit**2)
    joint_cap = ceil_div(2*hu*amp*(100*unit-107*hl), 50*unit**2)
    classes = (1,2,3,4,1,2)
    good = 0
    for j in range(depth_steps):
        tl = (3*unit*j)//depth_steps
        tu = ceil_div(3*unit*(j+1), depth_steps)
        dl = (el*hl*tl)//unit**2
        du = ceil_div(eu*hu*tu, unit**2)
        rl = isqrt(max(0, el*(unit**2-hu*tu)//unit))
        ru = sqrt_up(ceil_div(eu*(unit**2-hl*tl), unit))
        # All remaining pairs have |n|^2 >= 5.
        base = 5*unit-du
        far_denom = base - ceil_div(20 * ru**2, base)
        assert far_denom > 0
        far = ceil_div(unit**2, far_denom)
        for angles in angular_data:
            bins = [(far, unit-hl, 0)]
            for idx, (s, zl, zu) in enumerate(angles):
                vmin = (2*rl*zl)//unit
                vmax = ceil_div(2*ru*zu, unit)
                minus_denom = s*unit-du-vmax
                # Smaller neighbor: either safely above threshold, or
                # strictly lower than the marked squared frequency.
                if minus_denom <= 0 and s*unit >= vmin:
                    break
                plus_denom = s*unit-du+vmin
                assert plus_denom > 0
                avg = ceil_div(ceil_div(unit**2, minus_denom)
                               + ceil_div(unit**2, plus_denom), 2)
                bins.append((avg, pair_cap, classes[idx]))
            else:
                total = unit-hl
                value = 0
                ordered = sorted(bins, reverse=True)
                first_class = ordered[0][2]
                first_used = 0
                enforce_pair = bool(first_class)
                total = unit-hl
                value = 0
                for rank, (weight, cap, cls) in enumerate(ordered):
                    if enforce_pair and cls and cls != first_class:
                        cap = min(cap, max(0, joint_cap-first_used))
                        enforce_pair = False
                    used = min(total, cap)
                    if rank == 0:
                        first_used = used
                    value += weight*used
                    total -= used
                    if not total:
                        break
                if tu*eu*value < unit**4:
                    good += 1
    return good


def isoperimetric_ground_check():
    # Shoot -(P u')'=lambda*u, P=min(314*s/25,4,314*(1-s)/25).
    # v(s)=integral_0^s u; on [0,1/4] use the regular Bessel series.
    scale = 10**12
    steps = 40000
    arg = Fraction(316, 4*314)
    terms = [(-arg)**k / factorial(k)**2 for k in range(10)]
    v_terms = [val/(4*(k+1)) for k, val in enumerate(terms)]
    def bounds(vals):
        lo, hi = sum(vals), sum(vals[:-1])
        return lo.numerator*scale//lo.denominator, ceil_div(hi.numerator*scale, hi.denominator)
    ul, uu = bounds(terms)
    vl, vu = bounds(v_terms)
    for k in range(steps//4, 41*steps//50):
        # P bounds are expressed in units of 1/(25*steps).
        pl = min(314*k, 100*steps, 314*(steps-k-1))
        pu = min(314*(k+1), 100*steps, 314*(steps-k))
        next_vu = vu + ceil_div(uu, steps)
        next_ul = ul - ceil_div(316*next_vu, pl)
        next_uu = uu - 316*vl//pu
        next_vl = vl + next_ul//steps
        assert 0 < next_ul <= next_uu and 0 < next_vl <= next_vu
        ul, uu, vl, vu = next_ul, next_uu, next_vl, next_vu
    assert ul > scale//250
    assert 4*Fraction(355,113)**2*Fraction(8,25) < Fraction(316,25)
    print('Isoperimetric shooting lower bound positive through area 41/50.')


def main():
    isoperimetric_ground_check()
    sector_check()
    print('Half-sector bound below 24/25 verified.')
    meshes = [(32, 48), (64, 80), (96, 120)]
    angle_tables = [directions(na) for na, _ in meshes]
    checked = [0] * len(meshes)
    def cover(el, eu, hl, hu):
        if hl > eu:
            return
        level = 0
        if eu-el <= UNIT//200 and hu-hl <= UNIT//50:
            level = 1
        if eu-el <= UNIT//800 and hu-hl <= UNIT//200:
            level = 2
        na, nt = meshes[level]
        good = certified_cells(el, eu, hl, hu, angle_tables[level], nt)
        if 3*good >= na*nt:
            checked[level] += 1
            return
        if hu-hl > 4*(eu-el):
            m = (hl+hu)//2
            assert hl < m < hu
            cover(el,eu,hl,m)
            cover(el,eu,m,hu)
        else:
            m = (el+eu)//2
            assert el < m < eu, (el,eu,hl,hu,good)
            cover(el,m,hl,hu)
            cover(m,eu,hl,hu)
    cover(26*UNIT//100,30*UNIT//100,0,30*UNIT//100)
    cover(30*UNIT//100,32*UNIT//100,0,18*UNIT//100)
    print(f'Whole parameter cover verified; boxes by resolution {checked}.')


if __name__ == '__main__':
    main()
