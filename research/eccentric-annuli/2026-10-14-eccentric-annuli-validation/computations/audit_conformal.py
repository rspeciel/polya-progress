#!/usr/bin/env python3
"""Independent quadrature checks of the exact-map Galerkin implementation.

Checks the physical map, Fourier coefficients, mass parity blocks, energy
normalization and complete dense finite-matrix eigenvalue enumeration.
These are floating-point implementation checks, not certified bounds.
"""
import os
for key in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','VECLIB_MAXIMUM_THREADS'):
    os.environ[key]='1'
import hashlib
import importlib.util
import json
import argparse
from pathlib import Path
import numpy as np
from scipy.linalg import eigh
from scipy.special import roots_legendre
from numpy.polynomial.legendre import legvander, Legendre

HERE=Path(__file__).resolve().parent
SOURCE=HERE.parents[1]/'2026-10-14-eccentric-annuli-search/computations/conformal_spectrum.py'
spec=importlib.util.spec_from_file_location('conformal',SOURCE)
c=importlib.util.module_from_spec(spec)
spec.loader.exec_module(c)


def check(r,eta,family='sine'):
    d=eta*(1-r)
    if d:
        b=1+d*d-r*r
        q=(b-np.sqrt(b*b-4*d*d))/(2*d)
        a=(d+r-q)/(1-q*(d+r))
    else:
        q,a=0.,r
    ell=-np.log(a)
    d0,q0,a0,ell0=c.parameters(r,eta)
    parameter_error=max(abs(q-q0),abs(a-a0),abs(ell-ell0))
    theta=2*np.pi*np.arange(2048)/2048
    z=np.exp(1j*theta)
    outer=(z+q)/(1+q*z)
    inner=(a*z+q)/(1+q*a*z)
    boundary_error=max(np.max(abs(abs(outer)-1)),np.max(abs(abs(inner-d)-r)))
    nr,ma=4,6
    xg,wg=roots_legendre(256)
    x=(xg-1)*ell/2
    wg=wg*ell/2
    z=np.exp(x[:,None]+1j*theta[None,:])
    density=abs(z*(1-q*q)/(1+q*z)**2)**2
    fourier=np.fft.fft(density,axis=1)/len(theta)
    blocks,ell_root,area_root,_=c.mass_coefficients(r,eta,nr,ma,256,family)
    if family=='sine':
        radial=np.sqrt(2/ell)*np.sin((x[:,None]+ell)*np.arange(1,nr+1)[None,:]*np.pi/ell)
        derivative=np.sqrt(2/ell)*np.cos((x[:,None]+ell)*np.arange(1,nr+1)[None,:]*np.pi/ell)*np.arange(1,nr+1)[None,:]*np.pi/ell
    else:
        polynomials=legvander(xg,nr+1)
        radial=polynomials[:,:nr]-polynomials[:,2:nr+2]
        derivative=np.column_stack([(Legendre.basis(n)-Legendre.basis(n+2)).deriv()(xg)*2/ell for n in range(nr)])
    independent_blocks=np.einsum('ql,qi,qj,q->lij',fourier[:,:2*ma+1].real,radial,radial,wg)
    block_error=float(np.max(abs(blocks-independent_blocks)))
    area=float(np.sum(wg[:,None]*density)*2*np.pi/len(theta))
    results={'r':r,'eta':eta,'family':family,'parameter_error':float(parameter_error),
             'boundary_error':float(boundary_error),'mass_block_absolute_error':block_error,
             'area_relative_error':float(area/(np.pi*(1-r*r))-1),
             'fourier_imaginary_error':float(np.max(abs(fourier[:,:2*ma+1].imag)))}
    for parity in ['even','odd']:
        modes=np.arange(0 if parity=='even' else 1,ma+1)
        if parity=='even':
            angular=np.cos(modes[:,None]*theta[None,:])/np.sqrt(np.pi)
            angular[0]/=np.sqrt(2)
        else:
            angular=np.sin(modes[:,None]*theta[None,:])/np.sqrt(np.pi)
        amass=np.einsum('mt,qt,nt->qmn',angular,density,angular)*2*np.pi/len(theta)
        mass=np.einsum('qmn,qi,qj,q->minj',amass,radial,radial,wg).reshape(len(modes)*nr,-1)
        radial_mass=np.einsum('qi,qj,q->ij',radial,radial,wg)
        radial_stiffness=np.einsum('qi,qj,q->ij',derivative,derivative,wg)
        kinetic=np.zeros_like(mass)
        for j,m in enumerate(modes):
            kinetic[j*nr:(j+1)*nr,j*nr:(j+1)*nr]=radial_stiffness+m*m*radial_mass
        direct=eigh(kinetic,mass,eigvals_only=True)
        root=c.sector(blocks,ell_root,nr,ma,parity,len(direct),family)
        results[parity+'_spectrum_max_relative_error']=float(np.max(abs(root/direct-1)))
    assert parameter_error<1e-11 and boundary_error<1e-11
    assert block_error<1e-9
    assert abs(results['area_relative_error'])<1e-11
    assert results['even_spectrum_max_relative_error']<1e-9
    assert results['odd_spectrum_max_relative_error']<1e-9
    return results


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--family',choices=['sine','legendre'],default='sine')
    args=p.parse_args()
    results={'source':str(SOURCE),'source_sha256':hashlib.sha256(SOURCE.read_bytes()).hexdigest(),
             'method':'independent physical Jacobian on Gauss/trapezoid grid, directly assembled trigonometric sectors',
             'family':args.family,
             'cases':[check(r,eta,args.family) for r,eta in [(.2,0),(.2,.5),(.2,.95),(.6,.75),(.95,.95),(.2,.999)]]}
    (HERE/f'data/conformal_audit_{args.family}.json').write_text(json.dumps(results,indent=2)+'\n')
    print(json.dumps(results,indent=2))
