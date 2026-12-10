#!/usr/bin/env python3
"""Exact arithmetic controls and separately labeled spectral diagnostics.

The all-time signed-moment and continuum coarea proofs are in RESULT.md.
This checker validates their explicit integer constants and exact interval
coarea examples. Floating block means illustrate the asymptotic construction;
they do not certify an infinite spectrum or any planar-domain statement.
"""
from fractions import Fraction as F
from math import ceil, floor, fsum, sqrt
from pathlib import Path
import json


def t_constant(m):
    assert m >= 1
    return 64 * 3**m * m**(m+1)


def constant_checks():
    rows = []
    for order in range(1, 13):
        top = t_constant(order)
        start = (108*order*top)**2
        assert start >= 16 and 2*order <= start
        controls = []
        for m in range(1, order+1):
            tm = t_constant(m)
            # Coefficient in (20), before replacing it by T_m.
            original = F(80,3)*F(3,2)**m*(2*m)**(m+1)
            assert original <= tm <= top
            # Square of 18*T_m*sqrt(2*m/X0), relative to (15).
            ratio_square = F(18**2*tm**2*2*m, start)
            assert ratio_square < F(1,16)
            controls.append({'derivative_order':m,
                             'raw_negative_moment_coefficient':str(original),
                             'declared_coefficient':str(tm),
                             'relative_loss_squared_upper_bound':str(ratio_square)})
        rows.append({'max_derivative_order':order,
                     'T_M_exact':str(top),'X0_exact':str(start),
                     'sqrt_X0_exact':str(108*order*top),
                     'each_derivative':controls})
    return rows


def ceil_fraction(q):
    return -((-q.numerator)//q.denominator)


def interval_robin_integral(x, width):
    """Integrate #{j>=1: j<x+y} over 0<y<width, exactly."""
    points = {F(0),width}
    for j in range(1,ceil_fraction(x+width)+1):
        crossing=F(j)-x
        if 0 < crossing < width:
            points.add(crossing)
    points=sorted(points)
    integral=F(0)
    for left,right in zip(points,points[1:]):
        middle=(left+right)/2
        count=max(0,ceil_fraction(x+middle)-1)
        integral+=(right-left)*count
    return integral/width


def interval_coarea_checks():
    rows=[]
    for numerator in range(121):
        x=F(numerator,20)
        n=x.numerator//x.denominator
        r=x-n
        for width in (F(1,4),F(1,2),F(3,4),F(1)):
            formula=n+max(F(0),r-1+width)/width
            integrated=interval_robin_integral(x,width)
            assert formula==integrated
            strict_count=max(0,ceil_fraction(x)-1)
            assert strict_count <= formula <= x
            rows.append({'frequency_over_pi':str(x),'window_width':str(width),
                         'strict_dirichlet_count':strict_count,
                         'integrated_robin_average_exact':str(integrated)})
    return rows


def collapsed_block_diagnostics():
    rows=[]
    for power in (16,20,24):
        center=2**power
        root=sqrt(center)
        lower,upper=center-2*root,center+2*root
        first=max(1,ceil(lower-sqrt(lower)+0.5))
        last=floor(upper-sqrt(upper)+0.5)
        # Only the changed block is evaluated, not all earlier eigenvalues.
        values=[((1+sqrt(4*n-1))/2)**2 for n in range(first,last+1)]
        mean=fsum(values)/len(values)
        rows.append({'evidence':'floating diagnostic, not a certificate',
                     'center_exact':center,'halfwidth_exact':int(2*root),
                     'reference_formula':'lambda_n=((1+sqrt(4*n-1))/2)^2',
                     'first_reference_index':first,'last_reference_index':last,
                     'block_multiplicity':len(values),'collapsed_mean_display':mean,
                     'mean_offset_over_sqrt_center':(mean-center)/root,
                     'weak_count_at_mean':last,
                     'counting_excess_over_sqrt_mean':(last-mean)/sqrt(mean)})
    return rows


def main():
    constants=constant_checks()
    interval=interval_coarea_checks()
    diagnostics=collapsed_block_diagnostics()
    # The adaptive example's exact logarithm is bounded without floating point:
    # log(2)=integral_1^2 1/x dx < integral_1^2 1 dx=1.
    result={'status':'exact finite arithmetic controls passed',
            'constant_controls':constants,
            'exact_interval_coarea_cases':interval,
            'adaptive_window':{
                'final_normalized_frequency':'5/4',
                'strict_dirichlet_count':1,
                'accumulated_phase_exact':'log(2)',
                'omitted_transport_exact':'1-log(2)',
                'strict_inequality_proof':'1/x<1 on (1,2), so log(2)<1',
                'scope':'analytic calculation in RESULT.md; no transcendental numerical certification'},
            'floating_block_diagnostics':diagnostics,
            'verification_limit':'Finite rational controls only. Uniform heat-time signs, infinite boundary asymptotics and continuum coarea require the written analytic proofs. No domain counterexample or Lean proof is certified.'}
    path=Path(__file__).with_name('checks.json')
    path.write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps({'status':result['status'],
                      'derivative_orders_checked':len(constants),
                      'exact_interval_cases':len(interval),
                      'floating_block_diagnostics':diagnostics},indent=2))


if __name__=='__main__':
    main()
