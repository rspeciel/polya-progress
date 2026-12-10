"""Complete conforming polynomial spectra for neighboring conformal frequencies.

All eigenvalues are floating-point Ritz diagnostics, never continuum lower bounds.
The two real reflection sectors together span (1-r^2) P_P(x,y).
"""
import argparse
from fractions import Fraction
import json
import os
from pathlib import Path
import platform
import time

os.environ.setdefault('OPENBLAS_NUM_THREADS', '1')
os.environ.setdefault('OMP_NUM_THREADS', '1')
os.environ.setdefault('VECLIB_MAXIMUM_THREADS', '1')
import numpy as np
import scipy
from scipy.linalg import eigvalsh
from scipy.special import eval_jacobi, roots_legendre, jn_zeros
from threadpoolctl import threadpool_limits, threadpool_info


def assemble(P, m, a, b, Q=None):
    """Return cosine and sine mass matrices in an energy-orthonormal basis."""
    if m < 1 or P < 0 or abs(a)+abs(b) >= 1:
        raise ValueError('Require m>=1, P>=0, and |a|+|b|<1.')
    Q = Q or P + m + 10
    if 2*Q-1 < P+m+3:
        raise ValueError('Quadrature order below exact-polynomial requirement.')
    x,w = roots_legendre(Q)
    t,w = (x+1)/2,w/2
    radial=[]
    for l in range(P+1):
        n=np.arange((P-l)//2+1)
        norm=np.sqrt(4*np.pi*(n+1)**2/(2*n+l+2))
        radial.append((1-t[:,None])*t[:,None]**(l/2)
                      *eval_jacobi(n[None,:],1,l,2*t[:,None]-1)/norm)
    # Each Fourier coefficient is a list to retain coincident offsets (m=1).
    coeff={0:[(1.,0.),(a*a,float(m)),(b*b,float(m+1))]}
    for d,c,power in [(m,a,m/2),(m+1,b,(m+1)/2),(1,a*b,m+.5)]:
        coeff.setdefault(d,[]).append((c,power))
    weights={d:w*sum(c*t**p for c,p in terms) for d,terms in coeff.items()}
    cache={}
    def block(l,h,d):
        if d not in weights:
            return None
        key=(l,h,d)
        if key not in cache:
            cache[key]=np.pi*(radial[l].T@(weights[d][:,None]*radial[h]))
        return cache[key]
    matrices=[]
    for parity in [1,-1]:
        ls=list(range(0 if parity==1 else 1,P+1))
        starts=np.r_[0,np.cumsum([radial[l].shape[1] for l in ls])]
        M=np.zeros((starts[-1],starts[-1]))
        for i,l in enumerate(ls):
            si=slice(starts[i],starts[i+1])
            for j in range(i,len(ls)):
                h=ls[j];sj=slice(starts[j],starts[j+1])
                C=block(l,h,h-l)
                if l==0:
                    if C is not None:
                        M[si,sj]=C*(1 if h==0 else np.sqrt(2))
                else:
                    D=block(l,h,l+h)
                    if C is not None: M[si,sj]+=C
                    if D is not None: M[si,sj]+=parity*D
                if i!=j: M[sj,si]=M[si,sj].T
        matrices.append((M+M.T)/2)
    return matrices


def solve(P,m,a,b,Q=None):
    """All ordered Ritz eigenvalues, including every lower mode/multiplicity."""
    masses=assemble(P,m,a,b,Q)
    with threadpool_limits(limits=1):
        ev=[eigvalsh(M,driver='evr',check_finite=False) for M in masses if len(M)]
    if min(float(e.min()) for e in ev)<=0:
        raise ArithmeticError('Nonpositive computed mass eigenvalue.')
    return np.sort(np.concatenate([1/e for e in ev]))


def disk_spectrum(kmax):
    # sqrt(E)<=2sqrt(kmax)+20 is checked after full radial enumeration.
    radius=2*np.sqrt(kmax)+20
    out=[]
    for l in range(int(radius)+1):
        z=jn_zeros(l,int(radius/np.pi)+3)
        if z[-1] <= radius: raise ArithmeticError('Radial Bessel guard too small.')
        vals=(z[z<radius])**2
        out.extend(vals)
        if l: out.extend(vals)
    out=np.sort(out)
    if len(out)<kmax: raise ArithmeticError('Disk guard window too small.')
    return out[:kmax]


def run(P,m,astr,bstr,kmax,target,Q,output):
    a,b=Fraction(astr),Fraction(bstr)
    if not 1 <= target <= kmax:
        raise ValueError('Require 1 <= target <= kmax.')
    alpha=1+a*a/Fraction(m+1)+b*b/Fraction(m+2)
    started=time.time()
    vals=solve(P,m,float(a),float(b),Q)
    if kmax>=len(vals): raise ValueError('Need a guard band beyond kmax.')
    ratios=float(alpha)*vals[:kmax]/(4*np.arange(1,kmax+1))
    j=int(np.argmin(ratios));threshold=4*target/float(alpha)
    data={'P':P,'m':m,'a':str(a),'b':str(b),'alpha':str(alpha),'Q':Q or P+m+10,
          'dimension':len(vals),'kmax':kmax,'target_rank':target,'threshold':threshold,
          'target_count':int(np.count_nonzero(vals<threshold)),
          'target_ratio':float(float(alpha)*vals[target-1]/(4*target)),
          'threshold_nearest_ritz_distance':float(np.min(abs(vals-threshold))),
          'best_rank':j+1,'best_ritz':float(vals[j]),'best_ratio':float(ratios[j]),
          'guard_count':len(vals)-kmax,'seconds':time.time()-started,
          'evidence':'floating-point full-space Ritz spectrum; not a certificate',
          'python':platform.python_version(),'numpy':np.__version__,
          'scipy':scipy.__version__,'platform':platform.platform(),
          'threadpools':threadpool_info()}
    output=Path(output);output.parent.mkdir(parents=True,exist_ok=True)
    np.savez_compressed(output.with_suffix('.npz'),eigenvalues=vals,ratios=ratios)
    output.with_suffix('.json').write_text(json.dumps(data,indent=2)+'\n')
    print(json.dumps({k:v for k,v in data.items() if k not in ['threadpools','platform']}),flush=True)
    return data


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--P',type=int,required=True);p.add_argument('--m',type=int,required=True)
    p.add_argument('--a',default='9/20');p.add_argument('--b',default='9/20')
    p.add_argument('--kmax',type=int,required=True);p.add_argument('--target',type=int,required=True)
    p.add_argument('--Q',type=int,default=0);p.add_argument('--output',required=True)
    args=p.parse_args()
    run(args.P,args.m,args.a,args.b,args.kmax,args.target,args.Q or None,args.output)
