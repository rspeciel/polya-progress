"""Exact lower count for the area rows and all equilibrium masses b >= 10**16."""

from fractions import Fraction as F
from math import factorial, isqrt


TRIALS = {
    5: ([39518, 38936, 37222, 100000, 16800, 6957, 3423], F(737, 100)),
    6: ([46765, 45437, 42854, 100000, 23772, 10289, 5073], F(924, 100)),
    7: ([55338, 54576, 52332, 48726, 100000, 30521, 13772, 6780], F(1097, 100)),
    8: ([64190, 62487, 59173, 54422, 100000, 36332, 16964, 8288], F(1249, 100)),
    9: ([73918, 72967, 70163, 65653, 59669, 100000, 40925, 19567, 9399], F(1382, 100)),
}


def atan_interval(x, terms):
    partial = sum((-1) ** j * x ** (2*j + 1) / (2*j + 1) for j in range(terms))
    following = partial + (-1) ** terms * x ** (2*terms + 1) / (2*terms + 1)
    return min(partial, following), max(partial, following)


def sqrt_bounds(x):
    assert x >= 0
    scale = 10**8
    root = isqrt(x.numerator * scale**2 // x.denominator)
    return F(root, scale), F(root + 1, scale)


def area_coefficients():
    # pi = 16 atan(1/5) - 4 atan(1/239), by the tangent addition law.
    a, b = atan_interval(F(1, 5), 9)
    c, d = atan_interval(F(1, 239), 3)
    pi_center = F(314159265, 10**8)
    pi_lower, pi_upper = 16*a - 4*d, 16*b - 4*c
    assert pi_center - F(1, 10**8) < pi_lower < pi_upper < pi_center + F(1, 10**8)
    assert pi_upper < F(22, 7)
    result = {}
    for n in range(13):
        # On the centered interval of length 1/10, the coefficient is sinc(x)/10.
        x = pi_center * n / 10
        value = sum((-1) ** j * x ** (2*j) / factorial(2*j + 1) for j in range(17)) / 10
        # sinc(x)=integral_0^1 cos(tx) dt has derivative of magnitude <=1/2.
        # The integrated cosine Taylor remainder after degree 33 is x^34/35!.
        error = F(n, 200 * 10**8) + x**34 / (10 * factorial(35))
        assert error < F(1, 10**8)
        result[n] = (1 if n == 0 else 0) - value
    return result


def trial_bounds(m, coefficients, ceiling, beta):
    trial = {}
    for i, c in enumerate(coefficients):
        p = F(i) if m % 2 else F(i) + F(1, 2)
        trial[p] = trial[-p] = F(c, 100000)
    low = [j for j in trial if abs(j) <= F(m-1, 2)]
    assert len(low) == m
    size = sum(abs(x) for x in trial.values())
    for j in low:
        assert all((j-p).denominator == 1 for p in trial)
        residual = sum(beta[int(abs(j-p))] * x for p, x in trial.items())
        # <= 10^-8 coefficient error and <= 2/sqrt(b) boundary-charge contribution.
        assert abs(residual) + F(3, 10**8) * size < F(1, 160000)
    # Every low Gram has smallest eigenvalue >=1-m/10>=1/10;
    # the Euclidean norm of the m residuals is <=3 times their maximum.
    correction = F(1, 4000)
    assert 10 * 3 * F(1, 160000) < correction
    norm = sqrt_bounds(sum(x*x for x in trial.values()))[0]
    kinetic = sqrt_bounds(sum(p*p*x*x for p, x in trial.items()))[1]
    assert norm > correction
    assert (kinetic + F(m-1, 2)*correction)**2 < ceiling * (norm-correction)**2


def averaged_lower_bound(m, ceiling):
    # Symmetry makes the offset from the middle of every block uniform on [0,1/2].
    radius_squared = F(81, 4)
    bins = 64
    bound = F(0)
    for i in range(1, bins+1):
        offset = F(i, 2*bins)
        bottom = max((F(m-1, 2) + offset)**2, ceiling + offset**2)
        top = (F(m+1, 2) - offset)**2
        hi = sqrt_bounds(max(F(0), radius_squared - bottom))[0]
        lo = sqrt_bounds(max(F(0), radius_squared - top))[1]
        bound += 2 * max(F(0), hi - lo) / bins
    return bound


def main():
    beta = area_coefficients()
    total = F(0)
    for m, (coefficients, ceiling) in TRIALS.items():
        trial_bounds(m, coefficients, ceiling, beta)
        value = averaged_lower_bound(m, ceiling)
        print(m, "mean contribution exceeds", (10**5 * value).__floor__(), "/ 100000")
        total += value
    print("Total exceeds", (10**5 * total).__floor__(), "/ 100000")
    assert total == F(10298658007, 1600000000)
    assert total > F(643666, 100000) > F(81, 40) * F(22, 7)
    print("All rational inequalities passed.")


if __name__ == "__main__":
    main()
