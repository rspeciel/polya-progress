"""Complete low Ritz spectrum of the polynomial conformal trial space.
All angular sectors are retained. Floating-point results only.
"""
import os
os.environ.setdefault('OPENBLAS_NUM_THREADS','1')
os.environ.setdefault('OMP_NUM_THREADS','1')
import argparse,json,time
import numpy as np
from scipy.linalg import eigvalsh
from high_rank_conformal import Basis

def spectrum(B,m,c,kmax):
    d2,off=B.blocks(m);alpha=1+c*c/(m+1);vals=[];sizes=[]
    for residue in range(m):
        ls=[l for l in range(-B.P,B.P+1) if l%m==residue]
        dims=[len(B.M0[abs(l)]) for l in ls];starts=np.r_[0,np.cumsum(dims)]
        A=np.zeros((starts[-1],starts[-1]))
        for j,l in enumerate(ls):
            ii=slice(starts[j],starts[j+1]);A[ii,ii]=B.M0[abs(l)]+c*c*d2[abs(l)]
            if j+1<len(ls):
                ll=ls[j+1];key=(min(abs(l),abs(ll)),max(abs(l),abs(ll)))
                C=c*off[key];C=C if abs(l)<=abs(ll) else C.T
                jj=slice(starts[j+1],starts[j+2]);A[ii,jj]=C;A[jj,ii]=C.T
        ev=eigvalsh(A,subset_by_value=(alpha/(8*kmax),np.inf),check_finite=False,driver='evr')
        vals.extend(1/ev);sizes.append(len(A))
    vals=np.sort(vals)
    if len(vals)<kmax:raise RuntimeError('Insufficient returned eigenvalues; increase spectral window')
    vals=vals[:kmax];ratios=alpha*vals/(4*np.arange(1,kmax+1));j=int(np.argmin(ratios))
    return {'m':m,'c':c,'alpha':alpha,'P':B.P,'Q':B.Q,'dimension':(B.P+1)*(B.P+2)//2,
            'kmax':kmax,'best_rank':j+1,'best_ritz_eigenvalue':float(vals[j]),'best_ratio':float(ratios[j]),
            'eigenvalues':vals.tolist(),'sector_dimensions':sizes}

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--P',type=int,default=180);p.add_argument('--m',type=int,nargs='+',default=[24,48]);p.add_argument('--c',type=float,nargs='+',default=[.5,.95]);p.add_argument('--kmax',type=int,default=4000);p.add_argument('--output',default='conformal_spectrum.json');args=p.parse_args()
    t=time.time();B=Basis(args.P,args.P+max(args.m)+8);runs=[]
    for m in args.m:
        for c in args.c:
            r=spectrum(B,m,c,args.kmax);runs.append(r)
            with open(args.output,'w') as f:json.dump({'runs':runs,'elapsed_seconds':time.time()-t},f)
            print({k:v for k,v in r.items() if k not in ['eigenvalues','sector_dimensions']},'seconds',time.time()-t,flush=True)
