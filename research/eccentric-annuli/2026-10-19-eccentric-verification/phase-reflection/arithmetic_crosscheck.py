#!/usr/bin/env python3
"""Independent directed direct-order Bessel and scalar-convolution checks.

This is an additional diagnostic, not the exhaustive certificate. MPFR's
direct J_n/Y_n calls replace the certificate's recurrence; their outward
768-bit endpoints are converted to exact rationals for phase arithmetic.
"""
import argparse
import ctypes
import hashlib
import importlib.util
import json
from pathlib import Path
import random
import sys
import time

import gmpy2 as g

assert __debug__
sys.dont_write_bytecode = True
SCRIPT_DIR = Path(__file__).resolve().parent
SOURCE = SCRIPT_DIR.parents[1] / '2026-10-18-eccentric-proof-simplification' / 'verification'
parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument('library', type=Path)
parser.add_argument('--output', type=Path, default=SCRIPT_DIR)
args = parser.parse_args()
OUT = args.output.resolve()
if (OUT / 'arithmetic-crosscheck.json').exists():
    raise FileExistsError('Refusing to overwrite existing receipts. Select a new empty directory with --output.')
OUT.mkdir(parents=True, exist_ok=True)
library = args.library
lib = ctypes.CDLL(str(library))
fn = lib.circular_phase_quantized
fn.argtypes = [ctypes.c_ulong, ctypes.c_ulong, ctypes.c_ulong, ctypes.c_long,
               ctypes.POINTER(ctypes.c_long), ctypes.POINTER(ctypes.c_long)]
fn.restype = ctypes.c_int
begin = time.monotonic()


def product(a, b):
    values = [x*y for x in a for y in b]
    return min(values), max(values)


def square(a):
    if a[0] <= 0 <= a[1]:
        return g.mpq(0), max(a[0]**2, a[1]**2)
    return min(x*x for x in a), max(x*x for x in a)


def divide(a, b):
    assert b[0] > 0
    return product(a, (1/b[1], 1/b[0]))


def direct_bessel(kind, n, numerator, denominator):
    bounds = []
    for rounding in (g.RoundDown, g.RoundUp):
        with g.context(precision=768, round=rounding):
            t = g.mpfr(numerator)/denominator
            value = getattr(g, kind)(n, t)
            bounds.append(g.mpq(value))
    return tuple(bounds)


anchors = [(1,1), (9,8), (19,8), (3,1), (2561,128), (50,1),
           (12799,128), (12801,128), (199,1), (25599,128),
           (25601,128), (300,1), (400,1), (63873,128), (63999,128), (500,1)]
records = []
for numerator, denominator in anchors:
    floor = numerator//denominator
    ceil = (numerator+denominator-1)//denominator
    N = ceil+100
    real, imag = (ctypes.c_long*(N+1))(), (ctypes.c_long*(N+1))()
    assert fn(numerator, denominator, N, 24, real, imag) == 0
    orders = sorted({0,1, max(0,floor-2),max(0,floor-1),floor,ceil,ceil+1,N-1,N})
    for n in orders:
        j = direct_bessel('jn', n, numerator, denominator)
        y = direct_bessel('yn', n, numerator, denominator)
        j2, y2 = square(j), square(y)
        den = j2[0]+y2[0], j2[1]+y2[1]
        re = divide((y2[0]-j2[1], y2[1]-j2[0]), den)
        jy = product(j,y)
        im = divide((-2*jy[1], -2*jy[0]), den)
        for interval, integer in ((re,real[n]), (im,imag[n])):
            assert g.mpq(integer-1, 1<<24) <= interval[0]
            assert interval[1] <= g.mpq(integer+1, 1<<24)
    records.append(dict(t=f'{numerator}/{denominator}', orders=orders,
                        coordinate_checks=2*len(orders), status='pass'))

spec = importlib.util.spec_from_file_location('reflection', SOURCE / 'weighted_reflection_certificate.py')
module = importlib.util.module_from_spec(spec)
spec.loader.exec_module(module)
module.exact_prechecks()
rng = random.Random(20261019)
convolution_checks = 0
for N in range(1,25):
    Q = module.Q
    ur = [rng.randrange(-Q,Q+1) for _ in range(N+1)]
    vi = [rng.randrange(-Q,Q+1) for _ in range(N+1)]
    u = module.even_extension(ur)
    v = module.even_extension(vi)
    x = [Q-z for z in u]
    w = [Q+z for z in v]
    L = len(x)
    px,pw = module.packed_square(x),module.packed_square(w)
    for shift in range(0,L+2,2):
        direct = -2*Q*sum(x) + sum((u[j]-Q)*(u[j-shift]-Q)+v[j]*v[j-shift]
                                    for j in range(shift,L))
        if shift<L:
            offset = 8*(L-1+shift)
            rx = int.from_bytes(px[offset:offset+8], 'little')
            rw = int.from_bytes(pw[offset:offset+8], 'little')
            packed = rx+rw-2*Q*sum(w[:L-shift])+Q*Q*(L-shift)-2*Q*sum(x)
        else:
            packed = -2*Q*sum(x)
        assert packed == direct
        convolution_checks += 1

result = dict(status='pass', mpfr=g.mpfr_version(), precision=768,
              native_sha256=hashlib.sha256(library.read_bytes()).hexdigest(),
              direct_bessel_anchors=records,
              direct_bessel_coordinates=sum(r['coordinate_checks'] for r in records),
              scalar_convolution_checks=convolution_checks,
              elapsed_seconds=time.monotonic()-begin,
              limit='Diagnostic subset; exhaustive coverage is supplied by phase/reflection regeneration.')
with (OUT / 'arithmetic-crosscheck.json').open('x') as stream:
    json.dump(result, stream, indent=2)
    stream.write('\n')
print(json.dumps({k:v for k,v in result.items() if k != 'direct_bessel_anchors'}, indent=2))
