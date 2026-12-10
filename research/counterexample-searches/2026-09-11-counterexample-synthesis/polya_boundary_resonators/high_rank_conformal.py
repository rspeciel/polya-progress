"""Full polynomial trial-space inertia in the joint rank/corrugation regime.
Map f(z)=z+c*z**(m+1)/(m+1), 0<=c<1. Exact area pi*(1+c*c/(m+1)).
Entire degree-P conforming space, not a selected angular/radial shell.
Quadrature is exact for these polynomial moments in exact arithmetic.
Floating-point Schur inertias are exploratory; reverse elimination checks them.
"""
import os
os.environ.setdefault('OPENBLAS_NUM_THREADS','1')
os.environ.setdefault('OMP_NUM_THREADS','1')
import numpy as np,json,time,argparse
from scipy.special import eval_jacobi,roots_legendre,jn_zeros
from scipy.linalg import eigh,eigvalsh

class Basis:
    def __init__(self,P,Q=None):
        self.P=P;self.Q=Q or P+80
        x,w=roots_legendre(self.Q);self.t=(x+1)/2;self.w=w/2
        self.rad=[]
        for l in range(P+1):
            n=np.arange((P-l)//2+1)
            vals=eval_jacobi(n[None,:],1,l,(2*self.t-1)[:,None])
            norm=np.sqrt(4*np.pi*(n+1)**2/(2*n+l+2))
            R=(1-self.t[:,None])*self.t[:,None]**(l/2)*vals/norm
            if not np.all(np.isfinite(R)):raise FloatingPointError('nonfinite radial basis')
            self.rad.append(R)
        self.M0=[np.pi*(R.T@(self.w[:,None]*R)) for R in self.rad]
    def blocks(self,m):
        d2=[np.pi*(R.T@((self.w*self.t**m)[:,None]*R)) for R in self.rad]
        off={}
        w=self.w*self.t**(m/2)
        for l in range(-self.P,self.P-m+1):
            a=abs(l);b=abs(l+m);key=(min(a,b),max(a,b))
            if key not in off:
                off[key]=np.pi*(self.rad[key[0]].T@(w[:,None]*self.rad[key[1]]))
        return d2,off


def inertia_blocks(B,m,c,k,blocks,reverse=False,dense=False):
    d2,off=blocks;alpha=1+c*c/(m+1);T=4*k/alpha
    positive=0;minpivot=np.inf;maxnorm=0.;sector_counts=[]
    for residue in range(m):
        ls=[l for l in range(-B.P,B.P+1) if l%m==residue]
        if reverse:ls=ls[::-1]
        ds=[T*(B.M0[abs(l)]+c*c*d2[abs(l)])-np.eye(len(B.M0[abs(l)])) for l in ls]
        cs=[]
        for l,ll in zip(ls[:-1],ls[1:]):
            a,b=abs(l),abs(ll);key=(min(a,b),max(a,b));W=off[key]
            cs.append(T*c*(W if a<=b else W.T))
        if dense:
            size=sum(len(x) for x in ds);A=np.zeros((size,size));i=0
            for j,D in enumerate(ds):
                n=len(D);A[i:i+n,i:i+n]=D
                if j<len(cs):
                    nn=cs[j].shape[1];A[i:i+n,i+n:i+n+nn]=cs[j];A[i+n:i+n+nn,i:i+n]=cs[j].T
                i+=n
            ev=eigvalsh(A,check_finite=False,driver='evr');num=int((ev>0).sum());positive+=num;sector_counts.append(num)
            minpivot=min(minpivot,float(np.min(abs(ev))));maxnorm=max(maxnorm,float(np.max(abs(ev))))
        else:
            S=ds[0];num=0
            for j in range(len(ds)):
                ev,U=eigh(S,check_finite=False,driver='evr');num+=int((ev>0).sum())
                minpivot=min(minpivot,float(np.min(abs(ev))));maxnorm=max(maxnorm,float(np.max(abs(ev))))
                if j<len(cs):
                    X=U.T@cs[j];S=ds[j+1]-X.T@(X/ev[:,None]);S=(S+S.T)/2
            positive+=num;sector_counts.append(num)
    return {'count':positive,'deficit_k_minus_count':k-positive,'min_abs_schur_eigenvalue':minpivot,'max_abs_schur_eigenvalue':maxnorm,'sector_counts':sector_counts,'alpha':alpha,'threshold':T}


def disk_count(E):
    s=np.sqrt(E);total=0
    for l in range(int(s)+1):
        zeros=jn_zeros(l,max(1,int(s/np.pi)+2))
        total+=int((zeros*zeros<E).sum())*(1 if l==0 else 2)
    return total

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--k',type=int,default=2500);p.add_argument('--P',type=int,default=140);p.add_argument('--m',type=int,nargs='+',default=[6,12,24,48]);p.add_argument('--c',type=float,nargs='+',default=[.25,.5,.75,.95]);p.add_argument('--Q',type=int,default=0);p.add_argument('--reverse',action='store_true');p.add_argument('--dense',action='store_true');p.add_argument('--output',default='highrank.json');args=p.parse_args()
    t0=time.time();B=Basis(args.P,args.Q or args.P+max(args.m)+8)
    result={'k':args.k,'P':args.P,'Q':B.Q,'dimension':(args.P+1)*(args.P+2)//2,'disk_exact_bessel_count':disk_count(4*args.k),'runs':[]}
    print('basis',result,'seconds',time.time()-t0,flush=True)
    for m in args.m:
        blocks=B.blocks(m)
        for c in args.c:
            r=inertia_blocks(B,m,c,args.k,blocks,dense=args.dense);r.update({'m':m,'c':c,'m_over_sqrt_k':m/np.sqrt(args.k)})
            if args.reverse:r['reverse']=inertia_blocks(B,m,c,args.k,blocks,reverse=True)
            result['runs'].append(r);result['elapsed_seconds']=time.time()-t0
            with open(args.output,'w') as f:json.dump(result,f)
            print('m',m,'c',c,'count',r['count'],'deficit',r['deficit_k_minus_count'],'reverse',r.get('reverse',{}).get('count'),'minpivot',r['min_abs_schur_eigenvalue'],'maxnorm',r['max_abs_schur_eigenvalue'],'seconds',time.time()-t0,flush=True)
