"""Conforming threshold-count search for a periodic rectangular comb.
All spectral integers are exploratory floating-point evaluations.
The omitted Fourier DtN tail has an analytic positive upper bound.
"""
import os
os.environ.setdefault('OPENBLAS_NUM_THREADS','1')
os.environ.setdefault('OMP_NUM_THREADS','1')
import numpy as np
from scipy.linalg import eigvalsh
from dataclasses import dataclass

@dataclass(frozen=True)
class Port:
    center: float
    width: float
    depth: float
    side: int = 1  # 1 top, 0 bottom; bottom ports also supported


def sine_fourier(k, a, r, c=0.):
    """Integral of normalized sine on (c-a/2,c+a/2) against exp(-ikx)."""
    k=np.asarray(k)[:,None]; r=np.asarray(r)[None,:]
    z=k*a
    ans=np.sqrt(2*a)/(2j)*(np.exp(1j*np.pi*r/2)*np.sinc((np.pi*r-z)/(2*np.pi))
                           -np.exp(-1j*np.pi*r/2)*np.sinc((-np.pi*r-z)/(2*np.pi)))
    return np.exp(-1j*k*c)*ans


def dt_diag(k2,E,h):
    """Outgoing DN of (0,h): value specified on one side, zero on other."""
    z=k2-E
    out=np.empty_like(z,dtype=float)
    p=z>1e-12; m=z< -1e-12; zero=~(p|m)
    root=np.sqrt(z[p]); out[p]=root/np.tanh(h*root)
    root=np.sqrt(-z[m]); out[m]=root/np.tan(h*root)
    out[zero]=1/h
    return out


def dt_off(k2,E,h):
    """Off-diagonal DN coupling between the two ends of the base strip."""
    z=k2-E; out=np.zeros_like(z,dtype=float)
    p=(z>1e-12)&(h*np.sqrt(np.maximum(z,0))<700)
    m=z< -1e-12; zero=abs(z)<=1e-12
    root=np.sqrt(z[p]); out[p]=-root/np.sinh(h*root)
    root=np.sqrt(-z[m]); out[m]=-root/np.sin(h*root)
    out[zero]=-1/h
    return out


def rectangle_count(a,b,E):
    r=np.arange(1,int(np.sqrt(E)*a/np.pi)+1)
    roots=np.sqrt(np.maximum(0,E-(r*np.pi/a)**2))*b/np.pi
    return int(np.sum(np.maximum(0,np.ceil(roots)-1)))


def strip_count(q,H,E):
    nmax=int(np.sqrt(E)/(2*np.pi))+2
    n=np.arange(-nmax,nmax+1)
    roots=H/np.pi*np.sqrt(np.maximum(0,E-(2*np.pi*n+q)**2))
    return int(np.sum(np.maximum(0,np.ceil(roots)-1)))


def strip_ids(H,E):
    r=np.arange(1,int(H*np.sqrt(E)/np.pi)+1)
    return np.sqrt(np.maximum(0,E-(np.pi*r/H)**2)).sum()/np.pi


def prepare(H,ports,J,N,qgrid,Emax):
    modes=np.arange(1,J+1)
    n=np.arange(-N,N+1)
    C=[]; k2=[]
    side=np.repeat([p.side for p in ports],J)
    same=(side[:,None]==side[None,:])
    base=[]
    for q in qgrid:
        k=2*np.pi*n+q
        C.append(np.concatenate([sine_fourier(k,p.width,modes,p.center) for p in ports],axis=1))
        k2.append(k*k)
    C=np.asarray(C); k2=np.asarray(k2)
    t=N+.5; k0=2*np.pi*t
    # Matrix tail is positive. Its operator norm is at most its trace.
    # For two-side DtN the largest channel eigenvalue <= k*coth(H*kappa/2).
    topbottom=len(set(p.side for p in ports))>1
    tau=1/np.tanh((H/2 if topbottom else H)*np.sqrt(k0*k0-Emax))
    asum=0.
    for p in ports:
        rho=np.pi*modes/p.width
        if max(rho)>=k0:
            raise ValueError('Increase Fourier cutoff relative to trace modes')
        A=2*np.sqrt(2/p.width)*rho/(1-(rho/k0)**2)
        asum+=np.sum(A*A)
    beta=tau*asum/(4*np.pi**3)*(1/t**3+1/(2*t*t))
    rho2=np.concatenate([(np.pi*modes/p.width)**2 for p in ports])
    depths=np.repeat([p.depth for p in ports],J)
    return C,k2,same,beta,rho2,depths


def scan(H,ports,energies,J=8,N=160,g=64,shift=.371):
    qgrid=2*np.pi*((np.arange(g)+shift)/g-.5)
    C,k2,same,beta,rho2,depths=prepare(H,ports,J,N,qgrid,max(energies))
    area=H+sum(p.width*p.depth for p in ports)
    Cstar=C.conj().transpose(0,2,1)
    ans=[]
    eye=np.eye(J*len(ports))
    for E in energies:
        diag=dt_diag(k2,E,H)
        matrices=np.matmul(Cstar,diag[:,:,None]*C)
        if not np.all(same):
            off=dt_off(k2,E,H)
            matrices2=np.matmul(Cstar,off[:,:,None]*C)
            matrices=np.where(same,matrices,matrices2)
        tooth=np.empty(len(rho2))
        for i,(rho,h) in enumerate(zip(rho2,depths)):
            tooth[i]=dt_diag(np.array([rho]),E,h)[0]
        matrices+=np.diag(tooth)+beta*eye
        ev=np.linalg.eigvalsh(matrices)
        neg=(ev<0).sum(axis=1)
        nbase=np.array([strip_count(q,H,E) for q in qgrid])
        ncav=sum(rectangle_count(p.width,p.depth,E) for p in ports)
        counts=nbase+ncav+neg
        avg=counts.mean(); corrected=strip_ids(H,E)+ncav+neg.mean()
        ans.append((float(E),float(avg),float(avg-area*E/(4*np.pi)),
                    float(4*np.pi*avg/(area*E)),float(corrected-area*E/(4*np.pi)),
                    float(neg.mean()),int(ncav),float(np.min(abs(ev)))))
    return {'H':H,'ports':[p.__dict__ for p in ports], 'J':J,'N':N,'g':g,
            'shift':shift,'area':area,'tail_upper_norm':float(beta),
            'columns':['E','mean_count','surplus','ratio','base_corrected_surplus','mean_interface_inertia','cavity_count','min_abs_DtN_eigenvalue'],
            'rows':ans}

if __name__=='__main__':
    import json,time
    import argparse
    p=argparse.ArgumentParser(); p.add_argument('--quick',action='store_true');p.add_argument('--output',default='comb_scan.json')
    args=p.parse_args(); start=time.time(); results=[]
    Es=np.linspace(8.071,300.071,240 if args.quick else 600)
    geometries=[]
    for H in [1.,3.,8.]:
        for a in [.2,.4,.65,.85,.97]:
            for b in [.15,.35,.7,1.5]:
                geometries.append((H,[Port(.5,a,b)]))
    if args.quick: geometries=geometries[::5]
    for i,(H,ps) in enumerate(geometries):
        r=scan(H,ps,Es,J=6,N=96,g=32 if args.quick else 80)
        best=max(r['rows'],key=lambda x:x[2])
        results.append(r)
        with open(args.output,'w') as f:json.dump({'runs':results,'elapsed_seconds':time.time()-start},f)
        print(i,H,ps,'best surplus',best,'elapsed',time.time()-start,flush=True)
