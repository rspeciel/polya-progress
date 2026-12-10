"""Conforming Bloch Rayleigh-Ritz calculation for a periodic cross-strip domain.

The unit cell is (-1/2,1/2)^2.  Material is {|x|<w/2 or |y|<w/2}.
Each horizontal (vertical) trial is a longitudinal Bloch exponential times
an L2-normalized transverse Dirichlet sine, extended by zero.  Their span
is conforming.  All stiffness and mass cross terms are analytic.
Outputs from scipy are exploratory floating-point values, not certificates.
"""
import argparse
import json
from pathlib import Path
import numpy as np
from scipy.linalg import eigh


def sine_transform(t, r, w):
    """Integral of sqrt(2/w) sin(r*pi*(x/w+1/2))*exp(i*t*x)."""
    t = np.asarray(t)[..., None]
    r = np.asarray(r)
    a = t*w
    b = np.pi*r
    return np.sqrt(2*w)/(2j) * (np.exp(0.5j*b)*np.sinc((a+b)/(2*np.pi))
                                     - np.exp(-0.5j*b)*np.sinc((a-b)/(2*np.pi)))


def matrices(w, qx, qy, N, R):
    if not (0 < w < 1):
        raise ValueError('Require 0 < w < 1.')
    ns = np.arange(-N, N+1)
    rs = np.arange(1, R+1)
    k = 2*np.pi*ns + qx
    l = 2*np.pi*ns + qy
    fx = sine_transform(k, rs, w)
    fy = sine_transform(l, rs, w)
    cross = (fx.conj()[:,None,None,:]*fy.T[None,:,:,None]).reshape(len(ns)*R,-1)
    kh = np.repeat(k*k, R)
    lv = np.repeat(l*l, R)
    tr = (np.pi*rs/w)**2
    ah = (k[:,None]**2+tr[None,:]).ravel()
    av = (l[:,None]**2+tr[None,:]).ravel()
    ck = (kh[:,None]+lv[None,:])*cross
    d = len(ah)
    mass = np.block([[np.eye(d),cross],[cross.conj().T,np.eye(d)]])
    stiff = np.block([[np.diag(ah),ck],[ck.conj().T,np.diag(av)]])
    return stiff, mass


def spectrum(w, qx, qy, N, R, emax):
    K,M = matrices(w,qx,qy,N,R)
    return eigh(K,M,subset_by_value=(0,emax),check_finite=False,driver='gvx',eigvals_only=True)


def phase_grid(g, shifted=True):
    # Symmetries qx -> -qx, qy -> -qy, and qx <-> qy permit a triangle.
    # Integrate the first quadrant (0,pi)^2, with midpoint samples.
    if shifted:
        v = (np.arange(g)+0.5)*np.pi/g
    else:
        v = np.arange(g)*np.pi/g
    return [(v[i],v[j],1 if i==j else 2) for i in range(g) for j in range(i+1)]


def scan(w, N, R, g, emax, min_budget=0.0):
    area=2*w-w*w
    ev=[]; wt=[]
    for qx,qy,mult in phase_grid(g):
        a=spectrum(w,qx,qy,N,R,emax)
        ev.extend(a.tolist()); wt.extend([mult]*len(a))
    ev=np.asarray(ev); wt=np.asarray(wt)
    ix=np.argsort(ev); ev=ev[ix]; wt=wt[ix]
    # Group exact floating ties at a single endpoint.  All entries are kept.
    ind=np.r_[np.nonzero(np.diff(ev)!=0)[0],len(ev)-1]
    e=ev[ind]; occ=np.cumsum(wt)[ind]/g**2
    ratio=4*np.pi*occ/(area*e)
    allowed=area*e/(4*np.pi)>=min_budget
    if not np.any(allowed):
        return {'w':w,'N':N,'R':R,'g':g,'area':area,'empty':True}
    ii=np.nonzero(allowed)[0][np.argmax(ratio[allowed])]
    return {'w':w,'N':N,'R':R,'g':g,'dimension':2*(2*N+1)*R,'area':area,
            'max_ratio':float(ratio[ii]),'energy':float(e[ii]),'occupation':float(occ[ii]),
            'surplus':float(occ[ii]-area*e[ii]/(4*np.pi)),
            'phase_solves':len(phase_grid(g)), 'emax':emax}


def main():
    ap=argparse.ArgumentParser()
    ap.add_argument('--widths',nargs='+',type=float,default=[0.3,0.4,0.5,0.6,0.7,0.8])
    ap.add_argument('--N',type=int,default=4)
    ap.add_argument('--R',type=int,default=5)
    ap.add_argument('--g',type=int,default=12)
    ap.add_argument('--emax',type=float,default=300)
    ap.add_argument('--out',type=Path)
    args=ap.parse_args()
    results=[]
    for w in args.widths:
        res=scan(w,args.N,args.R,args.g,args.emax)
        results.append(res);print(json.dumps(res),flush=True)
        if args.out: args.out.write_text(json.dumps(results,indent=2)+'\n')

if __name__=='__main__':main()
