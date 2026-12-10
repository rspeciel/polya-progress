"""Exact numerical comparisons for the balanced nodal gaps; no third-party dependencies."""

from fractions import Fraction as F
from pathlib import Path
import runpy
import sys

sys.dont_write_bytecode = True
prior = Path(__file__).resolve().parents[1] / '2026-11-20-yang-heat-window' / 'verify.py'
h = runpy.run_path(str(prior))
check, exp = h['check'], h['exp_bounds']


def main():
    disk = h['disk_data']()  # checks every disk mode through Bessel radius 9.7
    t, B, H, K = map(F, ('0.0476','37.3701','23.058','2.51533'))
    check((25*B-40*disk[0][0])/9 < H, 'pentagonal head')
    check((6/(F('2.40482')**2-2))**2 < K, 'covariance gap product')
    alpha = t*B
    check(alpha**2*K > 1, 'unique minimum')
    l,u=F('1.31341'),F('1.31343')
    check(2*K*exp(alpha*(K/l-l))[1] < l*l, 'left derivative')
    check(2*K*exp(alpha*(K/u-u))[0] > u*u, 'right derivative')
    nodal=exp(alpha*u)[0]+2*exp(alpha*K/l)[0]
    S,T=H+2*B,H*H+2*B*B
    caps=list(map(F, ('165.46','205.62','265.20')))
    for r,z in zip([3,4,5],caps):
        coef=3-F(r,3)
        check(2*z>3*B and coef*z*z-4*S*z+3*T>0 and 2*coef*z>4*S, 'later Yang cap')
    lower=exp(t*H)[0]+(2+nodal)*exp(t*B)[0]+sum(exp(t*z)[0] for z in caps)
    upper=sum(exp(t*a)[1] for a,_ in disk)+295/(4*F('3.14159'))*exp(295*t-1)[1]
    check(lower>F('0.69931') and upper<F('0.699282'), 'separated heat bounds')
    print('PASS: all three balanced nodal terms jointly and all included disk modes/tail.')
    print('At t=0.0476 the lower heat bound exceeds 0.69931 and disk heat is below 0.699282.')
    print('The normalized rank-three infimum is at least 37.3701, in particular strictly above 37.37.')


if __name__=='__main__':
    main()
