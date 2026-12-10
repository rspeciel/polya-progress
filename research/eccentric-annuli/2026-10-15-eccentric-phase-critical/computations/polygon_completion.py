#!/usr/bin/env python3
"""Diagnostic positive Toeplitz completions preserving polygon repetitions.

The model linearizes small differences of the inner/outer orbit phases.
It is not asserted to be an actual Bessel shell or a proof of orbit density.
"""
import os
for name in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','VECLIB_MAXIMUM_THREADS'):
    os.environ[name]='1'
import argparse, json, math, time
from pathlib import Path
import numpy as np
from scipy.linalg import toeplitz, eigvalsh
from scipy.optimize import differential_evolution, minimize

HERE=Path(__file__).resolve().parent
# Each item is (harmonic, winding, independent base index, repeat factor).
# Base lengths: 2, 3sqrt3, 4sqrt2, 10sin(pi/5),10sin(2pi/5),
# 14sin(pi/7),14sin(2pi/7),14sin(3pi/7),16sin(pi/8),16sin(3pi/8).
ORBITS=[(2,1,0,2),(3,1,1,1),(4,1,2,1),(4,2,0,4),
        (5,1,3,1),(5,2,4,1),(6,1,0,3),(6,2,1,2),(6,3,0,6),
        (7,1,5,1),(7,2,6,1),(7,3,7,1),
        (8,1,8,1),(8,2,2,2),(8,3,9,1),(8,4,0,8)]

def coefficients(x,N):
    used=[o for o in ORBITS if o[0]<=N]; dim=1+max(o[2] for o in used)
    theta=x[:dim]; v=x[dim:]
    h=np.r_[.5,1j/(np.pi*np.arange(1,N+1))]
    for n,ell,b,q in used:
        multiplicity=1 if 2*ell==n else 2
        amp=multiplicity*np.sqrt(np.pi*np.sin(np.pi*ell/n)/n)
        h[n]+=amp*q*v[b]*np.exp(1j*(n*np.pi/2+np.pi/4+q*theta[b]))/(2*np.pi*n)
    return h

def objective(x,N):
    return -eigvalsh(toeplitz(coefficients(x,N)),subset_by_index=[0,0])[0]

def nonlinear_coefficients(x,N,s):
    used=[o for o in ORBITS if o[0]<=N]; dim=1+max(o[2] for o in used)
    outer=x[:dim];inner=x[dim:]
    h=np.r_[s/2,1j*s/(np.pi*np.arange(1,N+1))]
    for n,ell,b,q in used:
        multiplicity=1 if 2*ell==n else 2
        amp=multiplicity*np.sqrt(np.pi*np.sin(np.pi*ell/n)/n)
        h[n]+=amp*np.exp(1j*(n*np.pi/2+np.pi/4))*(np.exp(1j*q*outer[b])-np.exp(1j*q*inner[b]))/(2j*np.pi*n)
    return h

def nonlinear_objective(x,N,s):
    return -eigvalsh(toeplitz(nonlinear_coefficients(x,N,s)),subset_by_index=[0,0])[0]

def main(N,iterations,s=None):
    dim=1+max(o[2] for o in ORBITS if o[0]<=N)
    tic=time.time()
    fun=objective if s is None else nonlinear_objective
    args=(N,) if s is None else (N,s)
    bounds=[(0,2*np.pi)]*dim+([(-12,12)]*dim if s is None else [(0,2*np.pi)]*dim)
    result=differential_evolution(fun,bounds,
        args=args,seed=15102026,popsize=12,maxiter=iterations,polish=False,
        updating='immediate',tol=1e-8)
    polished=minimize(fun,result.x,args=args,method='Nelder-Mead',
        options={'maxiter':20000,'xatol':1e-11,'fatol':1e-11})
    x=polished.x if polished.fun<result.fun else result.x
    h=coefficients(x,N) if s is None else nonlinear_coefficients(x,N,s)
    eig=eigvalsh(toeplitz(h))
    model='linearized' if s is None else 'nonlinear'
    out=dict(status=f'diagnostic {model} polygon-phase model; no actual-shell realization theorem in this script',
        N=N,s=s,iterations=iterations,elapsed_seconds=time.time()-tic,
        smallest_eigenvalue=float(eig[0]),eigenvalues=eig.tolist(),x=x.tolist(),
        coefficients=[[float(z.real),float(z.imag)] for z in h])
    suffix='' if s is None else '_s'+str(s).replace('.','p')
    (HERE/f'polygon_completion_N{N}{suffix}.json').write_text(json.dumps(out,indent=2)+'\n')
    print(json.dumps(out,indent=2),flush=True)

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--degree',type=int,default=6)
    p.add_argument('--iterations',type=int,default=300);p.add_argument('--s',type=float);a=p.parse_args()
    main(a.degree,a.iterations,a.s)
