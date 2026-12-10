"""Exact localized count bounds for five billion rectangular holes."""
from fractions import Fraction as Q
import importlib.util
from math import factorial
from pathlib import Path

source = (Path(__file__).resolve().parents[1] /
          '2026-11-24-regular-witness-lattice-test' / 'rectangle_count.py')
spec = importlib.util.spec_from_file_location("rectangle_count", source)
rect = importlib.util.module_from_spec(spec)
spec.loader.exec_module(rect)
PI_LO, PI_HI = rect.pi_bounds()
M = 5_250_000
T = Q(5336,1469997999)
E = T/(1-T/4)
S = Q(1,10000)
RADIUS = 3150


def square(side, energy):
    lower = rect.rectangle_modes(side,side,energy,PI_HI)
    upper = rect.rectangle_modes(side,side,energy,PI_LO)
    if lower != upper:
        raise ArithmeticError("square count not resolved")
    return lower


def cluster_bound(box, holes, factor):
    inn = square(box,(1+S)*E)
    frame = square(box+2*RADIUS,(2+S)*E)-square(box-2*RADIUS,(2+S)*E)
    interior = factor*(1+S)*E*(box**2-42*holes)/(4*PI_LO)
    # Each count is an integer. Round the individual upper bound down.
    return inn-frame-int(interior), frame


def rectangular_pin_constant(side, width, height):
    # Bound every nonzero Neumann denominator from below and every
    # squared averaged cosine coefficient from above.
    scale, precision = 10**9, 10**5
    def ceil_ratio(a,b):
        return -((-a)//b)
    sines = []
    for k in range(side):
        x, z = PI_LO*k/(2*side), PI_HI*k/(2*side)
        low = scale*(x-z**3/6)
        sines.append(low.numerator//low.denominator)
    if any(s <= 0 for s in sines[1:]):
        raise ArithmeticError("sine enclosure")
    def weights(length):
        return [scale]+[min(2*scale,ceil_ratio(2*scale**3,(length*s)**2))
                        for s in sines[1:]]
    a, b = weights(width), weights(height)
    total = ceil_ratio(precision*scale**2,4*sines[1]**2)
    for k in range(side):
        for j in range(1 if k==0 else 0,side):
            total += ceil_ratio(precision*a[k]*b[j],4*(sines[k]**2+sines[j]**2))
    return Q(total,precision)


def verify():
    if sum(Q(6)**j/factorial(j) for j in range(20)) <= 401:
        raise ArithmeticError("layer exponential bound")
    if E*RADIUS**2 <= 36 or 40000+Q(16,9) >= 201**2:
        raise ArithmeticError("layer width")
    cost = M**2+7*M-Q(7,2)*5_000_000_000
    budget = int(T*cost/(4*PI_HI))
    if budget != 7_956_692 or int(T*cost/(4*PI_LO)) != budget:
        raise ArithmeticError("global graph budget")
    base = square(M+1,(1+S)*E)
    print(f"raised enclosing-square count {base}, permitted graph count {budget}")
    for side, holes, factor in [(720_000,4_860_000_000,Q(3,2)),
                                (750_000,4_220_000_000,Q(4,3)),
                                (800_000,4_730_000_000,Q(4,3)),
                                (825_000,5_000_000_000,Q(4,3))]:
        saving, frame = cluster_bound(side,holes,factor)
        if base-saving > budget or holes > (side//10)**2:
            raise ArithmeticError("single cluster not certified or cannot fit")
        print(f"box {side}, >= {holes} holes, factor {factor}: "
              f"frame {frame}, graph count <= {base-saving}")
    # Two rectangles at arbitrary relative displacement, with disjoint enlarged boxes.
    side, holes = 530_000, 2_500_000_000
    saving, frame = cluster_bound(side,holes,Q(4,3))
    if base-2*saving > budget or holes > (side//10)**2:
        raise ArithmeticError("two-cluster comparison")
    print(f"two boxes {side}, >= {holes} holes in each, factor 4/3: "
          f"graph count <= {base-2*saving}")
    if T*rectangular_pin_constant(150,7,8) >= Q(1,5):
        raise ArithmeticError("mass on pinned 150-squares")
    # For one free lattice coordinate: kernel <= sqrt(t/(4*pi*c))+t^2.
    # t^(3/2) <= t/500, sqrt(4*pi)<4 and 1/sqrt(c)<1001/1000.
    if T >= Q(1,500**2) or Q(9,1000)**5 < 120*T**3:
        raise ArithmeticError("lattice kernel tail")
    c = Q(1199,1200)
    if c*Q(1001,1000)**2 <= 1:
        raise ArithmeticError("near-frequency quadratic bound")
    heat = Q(68,25)*(Q(1001,1000)+4*T/500)**2
    if heat >= Q(11,4):
        raise ArithmeticError("local spectral density")
    mixed = Q(11,4)*Q(29,100)*Q(5,4)*T*M*M/(4*PI_LO)
    if int(mixed) > budget:
        raise ArithmeticError("dispersed mass budget")
    print(f"at least 71 percent of 150-squares pinned: graph count <= {int(mixed)}")
    pin = rectangular_pin_constant(300,7,8)
    if M%300 or T*pin >= Q(23,25) or T*300**2 >= 4:
        raise ArithmeticError("rectangular pin comparison")
    blocks = (M//300)**2
    print(f"one 7 by 8 pin per 300-square: t*C < 23/25, "
          f"{blocks} blocks, at least {blocks-budget} pinned suffice")
    # The one-point Poincare bound is s0²(1/4+2H_{s0-1}+sum r^-2).
    sidesmall = 75
    pin_constant = sidesmall**2*(Q(1,4)+sum(
        Q(2*r+1, r*r) for r in range(1,sidesmall)))
    if M%sidesmall or T*pin_constant >= Q(1,4):
        raise ArithmeticError("dispersed pin comparison")
    print(f"one vacancy per {sidesmall}-square: { (M//sidesmall)**2} "
          "blocks, t*C < 1/4, graph count 0")


if __name__ == "__main__":
    verify()
