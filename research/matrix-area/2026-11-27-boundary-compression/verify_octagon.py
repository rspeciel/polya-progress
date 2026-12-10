"""Exact certificate for the octagon-plus-center angular Riesz bound."""
from fractions import Fraction as F
from math import comb


P = F(200439, 1600000)
S = F(401, 3200)
L = F(623871, 5000000)
C = F(213, 2)
K = F(1, 8)
N = 8


def polynomial():
    # u=r^2, v=threshold. Coefficients of
    # 8p (2r)^8 [X(r,v) - 1 + C(v-L)].
    out = [[F(0) for _ in range(N + 1)] for _ in range(N + 1)]

    def add_power(coefficient, i, j, m):
        # Add coefficient * u^i v^j (1+u-v)^m.
        for a in range(m + 1):
            for b in range(m - a + 1):
                out[i+a][j+b] += (coefficient * comb(m, a)
                                    * comb(m-a, b) * (-1)**b)

    for k, c in enumerate((1, -32, 160, -256, 128)):
        power = 4 - k
        scale = c * 4**power
        add_power(8*P*scale, power, 0, 2*k)
        if k:
            factor = (1-P)*2*k*scale
            add_power(factor, power+1, 0, 2*k-1)
            add_power(-factor, power, 1, 2*k-1)
    out[4][0] -= 8*P*4**4*(1+C*L)
    out[4][1] += 8*P*4**4*C
    return out


def power_to_bernstein(coeffs, left, right):
    degree = len(coeffs)-1
    monomials = [
        (right-left)**j * sum(comb(i,j)*left**(i-j)*coeffs[i]
                              for i in range(j,degree+1))
        for j in range(degree+1)
    ]
    return [
        sum(monomials[j]*F(comb(i,j),comb(degree,j)) for j in range(i+1))
        for i in range(degree+1)
    ]


def transpose(rows):
    return list(map(list, zip(*rows)))


def bisect(coeffs):
    left, right = [], []
    while coeffs:
        left.append(coeffs[0])
        right.append(coeffs[-1])
        coeffs = [(x+y)/2 for x,y in zip(coeffs,coeffs[1:])]
    return left, right[::-1]


def certify(rows, depth=0):
    smallest = min(map(min,rows))
    if smallest > 0:
        return 1, depth, smallest
    if depth == 25:
        raise ValueError("positivity unresolved")
    halves = [bisect(col) for col in transpose(rows)]
    lower, upper = map(transpose,zip(*halves))
    a, b = certify(lower,depth+1), certify(upper,depth+1)
    return a[0]+b[0], max(a[1],b[1]), min(a[2],b[2])


def main():
    rows = [power_to_bernstein(row,L,S) for row in polynomial()]
    rows = transpose([power_to_bernstein(col,F(9,25),F(1)) for col in transpose(rows)])
    count, depth, margin = certify(rows)
    assert margin > F(1,10000)
    print(f"positive Bernstein rectangles = {count}, maximum depth = {depth}")
    print(f"smallest coefficient is greater than 1/10000")

    delta = S-L
    assert S-P < K*(S-K)
    assert 0 < C*delta/2 < F(1,25)
    # Use pi>3.14 in [sqrt(2C)/pi]*(2/3)*delta^(3/2)*(1+3C delta/50).
    assert 2*C*F(4,9)*delta**3*(1+3*C*delta/50)**2 < (F(314,100)*K*(S-K))**2
    # S < sin^2(pi/8), expressed without radicals.
    assert 2 < (2-4*S)**2 and 2-4*S>0 and S<F(1,4)
    assert 0<P<F(1,5) and 0<L<S and K<S
    assert (1-F(3,5))**2>P
    print("center, angular integral, separation and parameter checks passed")


if __name__ == "__main__":
    main()
