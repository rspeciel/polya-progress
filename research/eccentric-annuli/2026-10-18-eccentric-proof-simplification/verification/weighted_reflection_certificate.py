"""Rigorous one-dimensional reflection certificate on 20 <= t <= 500.

Proves Q_n(t) >= (27/20)t - 5 for every nonzero even integer n, where
Q_n(t) = sum_m (2 - |c_m(t)+c_{m-n}(t)|).

Dependencies: weighted_phase_quantize.c, root_bprime_verify.c, MPFR 4.x.
The independent certificate B'(t)<=t/2+3/5 on [1,1728] is used only
for the explicit midpoint-to-cell Lipschitz allowance.

All acceptance calculations use MPFR directed intervals or exact integers
and Fractions. Integer convolutions use Kronecker substitution with base
2^64; the coefficient bound is asserted, so no carry is lost. No floating
FFT is used. Floats appear only in progress reporting.

Example: python weighted_reflection_certificate.py --start 20 --stop 500
The CSV stores a rigorous common lower bound for Q_n throughout each cell.
"""

import argparse
import csv
import ctypes
from fractions import Fraction as F
from itertools import accumulate
from pathlib import Path
import struct
import subprocess
from time import monotonic

ROOT = Path(__file__).resolve().parent
BITS = 24
Q = 1 << BITS
RLO, RHI, RDEN = 2236067977, 2236067978, 10**9
ACOEFF = (-16, -12, -8, -4)
BCOEFF = (-2, 7, 3, 2)
GRID = 64
SAVE_SCALE = 1 << 20


def exact_prechecks():
    assert RLO*RLO < 5*RDEN*RDEN < RHI*RHI
    assert (1+F(3,Q))**3 < F(4,3)
    # log(3/2) lower bound from six alternating terms.
    loglo = sum((-1)**(j+1)*F(1, j*2**j) for j in range(1,7))
    assert loglo < F(5,12)
    # N>=t+100, t<=500 gives contour exponent < -34.
    assert 500*(F(5,12)-loglo)-100*loglo < -34
    # Two-sided discarded angular tail < 405 exp(-34) < 10^-9.
    term = total = F(1)
    for j in range(1,21):
        term *= F(34,j)
        total += term
    assert total > 405*10**9
    assert 18*18*500 < 405*405


def load_quantizer():
    source = ROOT/'weighted_phase_quantize.c'
    library = ROOT/'weighted_phase_quantize.so'
    dependency = ROOT/'root_bprime_verify.c'
    if not library.exists() or library.stat().st_mtime < max(source.stat().st_mtime,
                                                            dependency.stat().st_mtime):
        subprocess.run(['gcc','-std=c11','-O2','-shared','-fPIC',str(source),
                        '-Wl,-l:libmpfr.so.6','-o',str(library)],check=True)
    lib = ctypes.CDLL(str(library))
    fn = lib.circular_phase_quantized
    fn.argtypes = [ctypes.c_ulong,ctypes.c_ulong,ctypes.c_ulong,ctypes.c_long,
                   ctypes.POINTER(ctypes.c_long),ctypes.POINTER(ctypes.c_long)]
    fn.restype = ctypes.c_int
    return lib, fn


def nearest(n,d):
    return (n+d//2)//d if n>=0 else -((-n+d//2)//d)


def clipped(n):
    return max(-Q,min(Q,n))


def even_extension(v):
    return v[1:][::-1]+v


def packed_square(v):
    length=len(v)
    assert v==v[::-1]
    assert min(v)>=0 and max(v)<=2*Q
    assert length*(2*Q)**2 < 1<<64
    packed=int.from_bytes(struct.pack('<'+'Q'*length,*v),'little')
    return (packed*packed).to_bytes(8*(2*length-1),'little')


def p4_lower(fn, numerator, denominator):
    N=(numerator+denominator-1)//denominator+100
    rr=(ctypes.c_long*(N+1))()
    ii=(ctypes.c_long*(N+1))()
    rc=fn(numerator,denominator,N,BITS,rr,ii)
    if rc:
        raise ArithmeticError(f'MPFR phase quantization failed, code {rc}, t={numerator}/{denominator}')
    cre=list(rr);cim=list(ii)
    zr=cre[:];zi=cim[:]
    power_den=1
    # Even shifts 2,4,...,2N, followed by the common |n|>2N value.
    A=[0]*(N+1);B=[0]*(N+1)
    length=2*N+1
    for h in range(4):
        real=[clipped(nearest(z,power_den)) for z in zr]
        imag=[clipped(nearest(z,power_den)) for z in zi]
        xx=even_extension([Q-z for z in real])
        ww=even_extension([Q+z for z in imag])
        sx=sum(xx)
        px=packed_square(xx);pw=packed_square(ww)
        prefix=[0]+list(accumulate(ww))
        linear=-2*Q*sx
        for j in range(N):
            shift=2*(j+1)
            offset=8*(length-1+shift)
            rx=int.from_bytes(px[offset:offset+8],'little')
            rw=int.from_bytes(pw[offset:offset+8],'little')
            overlap=length-shift
            z=rx+rw-2*Q*prefix[overlap]+Q*Q*overlap+linear
            A[j]+=ACOEFF[h]*z
            B[j]+=BCOEFF[h]*z
        A[-1]+=ACOEFF[h]*linear
        B[-1]+=BCOEFF[h]*linear
        if h<3:
            pairs=[(zr[j]*cre[j]-zi[j]*cim[j],
                    zr[j]*cim[j]+zi[j]*cre[j]) for j in range(N+1)]
            zr=[z[0] for z in pairs];zi=[z[1] for z in pairs]
            power_den*=Q
    lows=[aa*RDEN+bb*(RLO if bb>=0 else RHI) for aa,bb in zip(A,B)]
    minimum=min(lows);worst=lows.index(minimum)
    # On retained orders each harmonic has error <=17/Q. The discarded
    # tail is <=4e-9 for each harmonic. The polynomial's coefficient
    # sum is <26/25, and its bilinear trace formula has sensitivity <=7.
    error=F(182,25)*(F(17*length,Q)+F(4,10**9))
    lower=F(minimum,25*Q*Q*RDEN)-error
    return lower, (2*(worst+1) if worst<N else -1)


def run(start,stop,csv_path):
    if not 20<=start<stop<=500:
        raise ValueError('Need integer endpoints 20 <= start < stop <= 500.')
    exact_prechecks()
    lib,fn=load_quantizer()
    del lib  # fn retains its library handle.
    begin=monotonic()
    least=None;least_cell=None;least_shift=None
    first,last=start*GRID,stop*GRID
    with open(csv_path,'w',newline='') as out:
        writer=csv.writer(out)
        writer.writerow(['cell_index','cell_denominator','q_lower_scaled',
                         'q_scale','worst_even_shift'])
        for n in range(first,last):
            anchor=F(2*n+1,2*GRID)
            right=F(n+1,GRID)
            sample,worst=p4_lower(fn,anchor.numerator,anchor.denominator)
            # |Q_n'| <=4 pi B' <=2 pi(t+6/5), and distance<=1/(2 GRID).
            lipschitz=F(44,7)*(right+F(6,5))*F(1,2*GRID)
            common_lower=sample-lipschitz
            target=F(27,20)*right-5
            margin=common_lower-target
            if margin<=0:
                raise ArithmeticError(f'Target failed cell [{n}/{GRID},{n+1}/{GRID}], '
                                      f'margin={margin}, worst shift={worst}')
            if least is None or margin<least:
                least,least_cell,least_shift=margin,n,worst
            scaled=common_lower.numerator*SAVE_SCALE//common_lower.denominator
            writer.writerow([n,GRID,scaled,SAVE_SCALE,worst])
            if (n-first+1)%512==0:
                out.flush()
                print(f'through {n+1}/{GRID}; least margin > {float(least):.10g}; '
                      f'elapsed {monotonic()-begin:.1f}s',flush=True)
    print(f'PASS {last-first} closed midpoint cells [{start},{stop}]; '
          f'Q_n(t)>=(27/20)t-5 for every nonzero even integer n.',flush=True)
    print(f'Least certified margin {least.numerator}/{least.denominator}; '
          f'cell [{least_cell}/{GRID},{least_cell+1}/{GRID}]; '
          f'worst even shift {least_shift}; elapsed {monotonic()-begin:.1f}s',flush=True)


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--start',type=int,default=20)
    parser.add_argument('--stop',type=int,default=500)
    parser.add_argument('--csv',default=str(ROOT/'weighted_reflection_cells.csv'))
    args=parser.parse_args()
    run(args.start,args.stop,args.csv)
