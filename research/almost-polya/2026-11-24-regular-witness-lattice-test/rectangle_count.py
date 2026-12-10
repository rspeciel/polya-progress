"""Count inclusive continuum rectangle modes for a rational lattice threshold."""
from fractions import Fraction as Q
from math import ceil, factorial, isqrt


def atan_bounds(inverse):
    x = Q(1, inverse)
    prefix = sum((-1)**j*x**(2*j+1)/(2*j+1) for j in range(10))
    return prefix, prefix + x**21/21


def pi_bounds():
    a, b = atan_bounds(5)
    c, d = atan_bounds(239)
    return 16*a-4*d, 16*b-4*c


def rectangle_modes(width, height, t, pi_approx):
    """Count i,j>=1 satisfying i²/width²+j²/height²<=t/pi_approx²."""
    energy = t/pi_approx**2
    x2 = width**2*energy
    count = 0
    for i in range(1, isqrt(x2.numerator//x2.denominator)+1):
        y2 = height**2*(energy-Q(i*i,width**2))
        count += isqrt(y2.numerator//y2.denominator)
    return count


def square_graph_count(m, t, lo, hi):
    """Test only the thin integer annulus left by two sine inequalities."""
    n = m+1
    base = rectangle_modes(n,n,t,hi)
    lower = t*n*n/hi**2
    upper = t*n*n/(lo**2*(1-t/4))
    limit = upper.numerator//upper.denominator
    for i in range(1, isqrt(limit)+1):
        inner = lower-i*i
        j0 = isqrt(max(0, inner.numerator//inner.denominator))+1
        for j in range(j0, isqrt(limit-i*i)+1):
            lower_sum, upper_sum = 0, 0
            for k in (i,j):
                x, z = lo*k/(2*n), hi*k/(2*n)
                lower_sum += 4*(x-x**3/6)**2
                upper_sum += 4*(z-z**3/6+z**5/120)**2
            if upper_sum <= t:
                base += 1
            elif lower_sum <= t:
                raise ArithmeticError("inconclusive sine enclosure")
    return base


def verify():
    m = 4_725_000
    t = Q(5336, 1469997999)
    cap = 223_233_890_123
    lo, hi = pi_bounds()
    count = rectangle_modes(m+1, m+1, t, lo)
    if count != rectangle_modes(m+1, m+1, t, hi) or count != 6_446_164:
        raise ArithmeticError("square count not isolated")
    full_cost = m*m+6*m
    allowance = full_cost-4*hi*count/(t*Q(9901,9900))
    max_loss = (cap-4*m)//24
    score = 4*hi*count/(t*(full_cost-max_loss))
    if int(allowance) != 12_123_859_055 or score >= Q(999975,1000000):
        raise ArithmeticError("weighted density cutoff")
    # 6x7 candidate holes. If all missing components have perimeter at most
    # 24 the certified bound above applies to any number of them.
    pairs = 5_000_000_000
    smallest_remaining = full_cost-4*pairs
    if 4*m+26*pairs > cap or 2*pairs > ((m-2)//9)**2:
        raise ArithmeticError("6 by 7 family does not fit")
    lower_budget = Q(9901,9900)*t*smallest_remaining/(4*hi)
    upper_budget = Q(9901,9900)*t*smallest_remaining/(4*lo)
    if int(lower_budget) != 6_443_888 or int(upper_budget) != 6_443_888:
        raise ArithmeticError("6 by 7 count budget")
    if 4*lo*count <= Q(9901,9900)*t*smallest_remaining:
        raise ArithmeticError("square comparison unexpectedly succeeds")
    # Independent budgets for site count and exposed edges. Sharpen w to 6.21.
    h, side = Q(1,525), 9000
    s, b = Q(1,2000), Q(16,25)
    T = t/h**2
    k = 1+Q(637,1000)*h+h*h/12
    y = h*(Q(1274,1000)+h/3+4*k/side)
    if 4*b/s+Q(16,9) >= Q(716,10)**2:
        raise ArithmeticError("logarithm argument")
    exp_lower = sum(Q(621,125)**j/factorial(j) for j in range(16))
    if exp_lower <= Q(1432,10):
        raise ArithmeticError("layer width")
    w = Q(621,100)
    paid = 100*(1-4*(1+s+b)*w/side)/(99*T)
    alpha = Q(24989,25000)
    gamma = Q(7,4)*alpha
    if alpha*k+gamma*y >= paid:
        raise ArithmeticError("affine global transfer")
    area0, perimeter0 = m*m, 4*m
    if 4*hi*count/t >= alpha*area0+gamma*perimeter0:
        raise ArithmeticError("square does not pay base cost")
    area1, perimeter1 = m*m-56*pairs, 4*m+30*pairs
    cost1 = alpha*area1+gamma*perimeter1
    budget = t*cost1/(4*hi)
    if int(budget) != 6_441_126 or int(t*cost1/(4*lo)) != int(budget):
        raise ArithmeticError("7 by 8 occupation budget")
    if not perimeter0*k < area0*y or not area1*y < perimeter1*k:
        raise ArithmeticError("weight tradeoff slopes")
    if 2*pairs > ((m-2)//10)**2:
        raise ArithmeticError("7 by 8 placements")
    def best_bound(pi):
        full = 4*pi*count/t
        best_gamma = (paid-k*full/area0)/(y-k*perimeter0/area0)
        best_alpha = (full-perimeter0*best_gamma)/area0
        return t*(area1*best_alpha+perimeter1*best_gamma)/(4*pi)
    # As a function of pi this expression is a constant plus a constant/pi.
    if any(int(best_bound(pi)) != 6_441_190 for pi in (lo, hi)):
        raise ArithmeticError("optimized affine budget")
    # Lower Ritz count in a slightly shorter square via M >= I-K/4.
    near = 4_724_850
    lower_count = rectangle_modes(near+1, near+1, t/(1+t/4), hi)
    near_cost = alpha*near**2+4*gamma*near
    if lower_count != 6_445_792 or 4*lo*lower_count <= t*near_cost:
        raise ArithmeticError("discounted area counterexample")
    minimum_cost = 4*lo*lower_count/t * (k+Q(7,4)*y)/(near**2+7*near)
    if minimum_cost <= paid or y*near**2 <= 4*near*k:
        raise ArithmeticError("weight tradeoff at the smaller rectangle")

    # Bigger host, identical threshold and genuinely full payment for area.
    large_side = 10000
    large_m = 525*large_side
    large_y = h*(Q(1274,1000)+h/3+4*k/large_side)
    large_paid = 100*(1-4*(1+s+b)*w/large_side)/(99*T)
    if k+Q(7,4)*large_y >= large_paid:
        raise ArithmeticError("full area row")
    large_count = rectangle_modes(large_m+1,large_m+1,t,hi)
    large_cost = large_m**2+7*large_m-Q(7,2)*pairs
    large_budget = t*large_cost/(4*hi)
    if (large_count != rectangle_modes(large_m+1,large_m+1,t,lo)
            or large_count != 7_958_533 or int(large_budget) != 7_956_692
            or int(t*large_cost/(4*lo)) != int(large_budget)):
        raise ArithmeticError("larger host 7 by 8 budget")
    theta = 1-t/4
    cap_large = ceil((1-Q(99,100)*theta)*large_m**2 /
                     (Q(99,100)*theta*Q(7,4)-Q(1,2)))
    if cap_large != 223_651_208_144:
        raise ArithmeticError("maximizing graph perimeter")
    if 4*(Q(7,4)*theta-Q(1,2)) < large_m*t/4:
        raise ArithmeticError("graph-to-triangle perimeter reserve")
    for width in (1,large_m):
        for height in (1,large_m):
            cost = width*height+Q(7,2)*(width+height)
            if theta*cost < (width+1)*(height+1):
                raise ArithmeticError("rectangle graph budget")
    graph_count = square_graph_count(large_m,t,lo,hi)
    print(f"exact full graph count {graph_count}; for 7 by 8 holes, "
          f"the graph loss needed is {graph_count-int(large_budget)}")
    print(f"side {near} has at least {lower_count} conforming modes: "
          "discounted-area inequality fails on this rectangle")
    print("side 5250000: full area plus 7/4 perimeter is funded, "
          "all rectangles with holes of perimeter <=28 pass")
    print(f"larger host count {large_count}; 7 by 8 holes need a loss of "
          f"{large_count-int(large_budget)}")
    print("discounted budget clears holes of perimeter <=28 in its full outer box")
    print("7 by 8 holes require a loss of 5038 square modes for the selected weights")
    print("best affine budget using the same square comparison requires a loss of 4974")
    print(f"square side {m+1}, exact inclusive count {count}")
    print(f"allowed weighted loss {int(allowance)}, "
          f"worst loss from holes of perimeter <=24 under the cap {max_loss}")
    print("all these masks have weighted score < 0.999975")
    print(f"{pairs} separated 6 by 7 holes require a count loss of {count-int(lower_budget)}")


if __name__ == "__main__":
    verify()
