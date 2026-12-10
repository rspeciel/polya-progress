#!/usr/bin/env python3
"""Conforming sine/Fourier Ritz spectra on the exact eccentric annulus.

All arithmetic and Gauss integration are floating point, not certificates.
Reflection-even and reflection-odd sectors are both diagonalized densely.
"""
import os
for key in ('OPENBLAS_NUM_THREADS', 'OMP_NUM_THREADS', 'VECLIB_MAXIMUM_THREADS'):
    os.environ[key] = '1'
import argparse
import json
import platform
import time
from pathlib import Path
import numpy as np
import scipy
from scipy.linalg import eigh, cholesky, solve_triangular
from scipy.special import roots_legendre
from numpy.polynomial.legendre import legvander


def parameters(r, eta):
    assert 0 < r < 1 and 0 <= eta < 1
    d = eta * (1-r)
    delta = np.sqrt((1-(d+r)**2)*(1-(d-r)**2))
    q = 2*d/(1+d*d-r*r+delta)
    a = 2*r/(1-d*d+r*r+delta)
    ell = -np.log(a)
    return d, q, a, ell


def mass_coefficients(r, eta, nr, ma, quadrature, family='sine'):
    d, q, a, ell = parameters(r, eta)
    nodes, weights = roots_legendre(quadrature)
    x = (nodes-1)*ell/2
    weights = weights*ell/2
    if family=='sine':
        radial = np.sqrt(2/ell)*np.sin(np.outer(x+ell, np.arange(1,nr+1)*np.pi/ell))
    else:
        polynomials=legvander(nodes,nr+1)
        radial=polynomials[:,:nr]-polynomials[:,2:nr+2]
    z = q*np.exp(x)
    orders = np.arange(2*ma+1)
    coeff = ((1-q*q)**2*np.exp(2*x)[:,None]
             * (-z[:,None])**orders[None,:]
             * ((orders[None,:]+1)+(1-orders[None,:])*z[:,None]**2)
             / (1-z[:,None]**2)**3)
    blocks = np.einsum('ql,qi,qj,q->lij', coeff,radial,radial,weights,optimize=True)
    area = float(2*np.pi*np.dot(weights,coeff[:,0]))
    return blocks, ell, area, {'d':d,'q':q,'a':a,'ell':ell}


def sector(blocks, ell, nr, ma, parity, count, family='sine'):
    modes = np.arange(0 if parity=='even' else 1,ma+1)
    signs = 1 if parity=='even' else -1
    mass = blocks[abs(modes[:,None]-modes[None,:])] + signs*blocks[modes[:,None]+modes[None,:]]
    if parity=='even':
        mass[0] /= np.sqrt(2)
        mass[:,0] /= np.sqrt(2)
    if family=='sine':
        mass = mass.transpose(0,2,1,3).reshape(len(modes)*nr,len(modes)*nr)
        kinetic = ((np.arange(1,nr+1)*np.pi/ell)[None,:]**2+modes[:,None]**2).ravel()
        scale = 1/np.sqrt(kinetic)
        compact = mass*scale[:,None]*scale[None,:]
    else:
        # Shen Dirichlet basis P_n-P_{n+2}; analytic radial mass/stiffness.
        n=np.arange(nr)
        radial_mass=np.diag(ell*(1/(2*n+1)+1/(2*n+5)))
        if nr>2:
            off=-ell/(2*np.arange(nr-2)+5)
            radial_mass+=np.diag(off,2)+np.diag(off,-2)
        radial_stiffness=np.diag(4*(2*n+3)/ell)
        transforms=[]
        for m in modes:
            chol=cholesky(radial_stiffness+m*m*radial_mass,lower=True)
            transforms.append(solve_triangular(chol,np.eye(nr),lower=True))
        transforms=np.asarray(transforms)
        compact=np.einsum('aij,abjk,blk->abil',transforms,mass,transforms,optimize=True)
        compact=compact.transpose(0,2,1,3).reshape(len(modes)*nr,len(modes)*nr)
    compact = (compact+compact.T)/2
    n = compact.shape[0]
    values = eigh(compact,subset_by_index=[max(0,n-count),n-1],eigvals_only=True,driver='evr',check_finite=False)
    assert min(values)>0
    return 1/values[::-1]


def solve(r,eta,nr=24,ma=50,count=256,quadrature=None,family='sine'):
    start=time.time()
    quadrature=quadrature or max(100,4*nr)
    blocks,ell,area,mobius=mass_coefficients(r,eta,nr,ma,quadrature,family)
    even=sector(blocks,ell,nr,ma,'even',count,family)
    odd=sector(blocks,ell,nr,ma,'odd',count,family)
    vals=np.sort(np.r_[even,odd])[:count]
    ranks=np.arange(1,len(vals)+1)
    ratios=(1-r*r)*vals/(4*ranks)
    best=int(np.argmin(ratios))
    return {'r':r,'eta':eta,**mobius,'nr':nr,'ma':ma,'quadrature':quadrature,'family':family,
            'dimension':nr*(2*ma+1),'count':len(vals),'eigenvalues':vals.tolist(),
            'even_eigenvalues':even.tolist(),'odd_eigenvalues':odd.tolist(),
            'best_rank':best+1,'best_ratio':float(ratios[best]),
            'best_count_deficit':float(ranks[best]*(ratios[best]-1)),
            'quadrature_area_relative_error':float(area/(np.pi*(1-r*r))-1),
            'elapsed_seconds':time.time()-start}


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--r',type=float,required=True);p.add_argument('--eta',type=float,required=True)
    p.add_argument('--nr',type=int,default=24);p.add_argument('--ma',type=int,default=50)
    p.add_argument('--count',type=int,default=256);p.add_argument('--quadrature',type=int)
    p.add_argument('--family',choices=['sine','legendre'],default='sine')
    p.add_argument('--output',required=True)
    args=p.parse_args()
    rec=solve(args.r,args.eta,args.nr,args.ma,args.count,args.quadrature,args.family)
    rec['environment']={'python':platform.python_version(),'numpy':np.__version__,'scipy':scipy.__version__}
    Path(args.output).write_text(json.dumps(rec,indent=2)+'\n')
    print(json.dumps({k:v for k,v in rec.items() if not isinstance(v,list)}),flush=True)
