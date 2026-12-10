#!/usr/bin/env python3
"""One fixed inverse-density diagnostic: unit square, E=10,20,40,80.

Rational moments and absolute Bessel-series remainder bounds, no quadrature.
Prints JSON. A positive result at this one energy is not a CM certificate.
"""
from fractions import Fraction as F
from math import factorial, comb
import json

ENERGIES = [F(10), F(20), F(40), F(80)]
ORDER = 100


def add(*polynomials):
    result = {}
    for p in polynomials:
        for exponent, coefficient in p.items():
            result[exponent] = result.get(exponent, 0)+coefficient
    return result


def mul(p, q):
    result = {}
    for (i, j, k), coefficient in p.items():
        for (a, b, c), other in q.items():
            exponent = i+a, j+b, k+c
            result[exponent] = result.get(exponent, 0)+coefficient*other
    return result


def square(p):
    return mul(p, p)


def one_dimensional_moments_four(order):
    u, v, w = {(1, 0, 0): 1}, {(0, 1, 0): 1}, {(0, 0, 1): 1}
    polynomials = [
        add(square(u), square(v), square(w), square(add(u, v, w))),
        add(square(u), square(add(v, w)), square(w), square(add(u, v))),
        add(square(add(u, v)), square(v), square(add(v, w)), square(add(u, v, w))),
    ]
    powers = [{(0, 0, 0): 1} for _ in range(3)]
    facts = [factorial(i) for i in range(2*order+5)]
    moments = []
    for k in range(order+1):
        numerator = 8*sum(coefficient*facts[i]*facts[j]*facts[l]
                          for power in powers
                          for (i, j, l), coefficient in power.items())
        moments.append(F(numerator, facts[2*k+4]))
        if k != order:
            powers = [mul(power, q) for power, q in zip(powers, polynomials)]
    assert moments[0] == 1 and moments[1] == F(2, 3)
    return moments


def planar_moments(mu):
    return [sum(F(comb(k, j))*mu[j]*mu[k-j] for j in range(k+1))
            for k in range(len(mu))]


def series_enclosure(n, moments, a_max, energy):
    total = sum((-1)**k*moments[k]*energy**(k+n)
                / (factorial(k)*factorial(k+n)) for k in range(ORDER+1))
    first = ORDER+1
    # Beyond first, the ratios of these absolute majorant terms decrease.
    ratio = F(a_max)*energy/((first+1)*(first+n+1))
    assert ratio < 1
    initial_bound = F(a_max)**first*energy**(first+n) / (
        factorial(first)*factorial(first+n))
    error = initial_bound/(1-ratio)
    return total-error, total+error, error


def atan_bounds(q, terms):
    subtotal = sum(F((-1)**k, (2*k+1)*q**(2*k+1)) for k in range(terms))
    next_term = F((-1)**terms, (2*terms+1)*q**(2*terms+1))
    return min(subtotal, subtotal+next_term), max(subtotal, subtotal+next_term)


def main():
    mu2 = [F(2, (2*k+1)*(2*k+2)) for k in range(ORDER+1)]
    mu4 = one_dimensional_moments_four(ORDER)
    m2, m4 = planar_moments(mu2), planar_moments(mu4)
    a_lo, a_hi = atan_bounds(5, 50)
    b_lo, b_hi = atan_bounds(239, 15)
    pi_lo, pi_hi = 16*a_lo-4*b_hi, 16*a_hi-4*b_lo
    assert F(3) < pi_lo < pi_hi < F(22, 7)
    evaluations = []
    for energy in ENERGIES:
        s2lo, s2hi, err2 = series_enclosure(2, m2, 2, energy)
        s4lo, s4hi, err4 = series_enclosure(4, m4, 8, energy)
        assert s2lo > 0 and s4lo > 0
        g2lo, g2hi = s2lo/(4*pi_hi**2), s2hi/(4*pi_lo**2)
        g4lo, g4hi = s4lo/pi_hi**4, s4hi/pi_lo**4
        jlo, jhi = g2lo-g4hi, g2hi-g4lo
        evaluations.append({
            'energy': str(energy),
            'series_absolute_error_n2': str(err2), 'series_absolute_error_n4': str(err4),
            'g2_bounds': [str(g2lo), str(g2hi)],
            'g4_bounds': [str(g4lo), str(g4hi)],
            'j2_density_bounds': [str(jlo), str(jhi)],
            'certified_positive': jlo > 0, 'certified_negative': jhi < 0,
            'display_only': {'g2': float(g2lo), 'g4': float(g4lo),
                             'j2_lower': float(jlo), 'j2_upper': float(jhi)},
        })
    print(json.dumps({
        'domain': '(0,1)^2', 'energies': [str(x) for x in ENERGIES],
        'maximum_included_series_index': ORDER,
        'claim': 'Inverse density for J2 at four prescribed energies only; no CM verdict',
        'one_dimensional_moments_n2': [str(x) for x in mu2],
        'one_dimensional_moments_n4': [str(x) for x in mu4],
        'pi_bounds': [str(pi_lo), str(pi_hi)],
        'evaluations': evaluations,
    }, indent=2))


if __name__ == '__main__':
    main()
