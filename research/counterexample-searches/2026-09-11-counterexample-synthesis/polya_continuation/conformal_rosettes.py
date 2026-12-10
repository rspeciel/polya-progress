"""Conforming polynomial Ritz calculations on explicit starlike conformal images.

f(z)=z prod_j (1-a_j exp(i phi_j) z^m)^(-2 w_j/m), sum w_j=1.
Positive w_j and 0<=a_j<1 make Re(z f'/f)>0, hence f is univalent.
The unit-disk Dirichlet energy matrix is exactly the identity in this basis.
All numeric mass integrations and eigenvalues are exploratory.
"""
from __future__ import annotations
import argparse,json
from pathlib import Path
import numpy as np
from numpy.polynomial.legendre import leggauss
from scipy.special import eval_jacobi,hyp2f1,jn_zeros
from scipy.linalg import eigvalsh
from threadpoolctl import threadpool_limits


def coefficients(symmetry,atoms,tolerance=1e-17):
    # atoms are (radial parameter, weight, argument).
    if abs(sum(x[1] for x in atoms)-1)>1e-12 or any(a<0 or a>=1 or w<=0 for a,w,ph in atoms):
        raise ValueError('Invalid starlike parameters')
    amax=max(x[0] for x in atoms)
    length=1 if amax==0 else int(np.ceil((abs(np.log(tolerance))+12)/abs(np.log(amax))))+10
    c=np.zeros(length,dtype=complex);c[0]=1
    for a,w,phi in atoms:
        p=2*w/symmetry
        b=np.ones(length,dtype=complex)
        factor=a*np.exp(1j*phi)
        for j in range(1,length):b[j]=b[j-1]*(p+j-1)/j*factor
        c=np.convolve(c,b)[:length]
    derivative=c*(symmetry*np.arange(length)+1)
    area_factor=float(np.sum((symmetry*np.arange(length)+1)*np.abs(c)**2))
    return c,derivative,area_factor


class DiskPolynomialSpace:
    def __init__(self,degree=40,nrad=90):
        self.degree=degree;self.nrad=nrad
        x,w=leggauss(nrad);self.t=(x+1)/2;self.weights=w/2
        self.radial={}
        for angular in range(-degree,degree+1):
            m=abs(angular);nmax=(degree-m)//2
            n=np.arange(nmax+1)
            knorm=4*np.pi*(n+1)**2/(2*n+m+2)
            self.radial[angular]=np.array([
                self.t**(m/2)*(1-self.t)*eval_jacobi(j,1,m,2*self.t-1)/np.sqrt(knorm[j])
                for j in n])
        self.dimension=(degree+1)*(degree+2)//2

    def mass_spectrum(self,symmetry,atoms,kmax=250):
        c,b,alpha=coefficients(symmetry,atoms)
        tpow=self.t**(symmetry/2)
        power=tpow[:,None]**(2*np.arange(len(b))[None,:])
        maxq=2*self.degree//symmetry
        fourier=[]
        for q in range(maxq+1):
            v=power[:,:len(b)-q]@(b[q:]*np.conj(b[:len(b)-q]))
            fourier.append(tpow**q*v)
        evs=[];minmass=np.inf
        for sector in range(symmetry):
            angles=[m for m in self.radial if m%symmetry==sector]
            sizes=[len(self.radial[m]) for m in angles]
            indices=np.r_[0,np.cumsum(sizes)]
            mass=np.empty((indices[-1],indices[-1]),dtype=complex)
            for i,mi in enumerate(angles):
                for j in range(i,len(angles)):
                    mj=angles[j];q=(mj-mi)//symmetry
                    # Integral of conjugate e^{i mi theta} e^{i mj theta}
                    # selects coefficient W_{mi-mj}=conjugate W_q.
                    weight=np.pi*self.weights*np.conj(fourier[q])
                    block=(self.radial[mi]*weight[None,:])@self.radial[mj].T
                    si=slice(indices[i],indices[i+1]);sj=slice(indices[j],indices[j+1])
                    mass[si,sj]=block;mass[sj,si]=block.conj().T
            mass=(mass+mass.conj().T)/2
            if np.max(np.abs(mass.imag))<1e-14:mass=mass.real
            vals=eigvalsh(mass,subset_by_index=(max(0,len(mass)-kmax),len(mass)-1))
            if vals[0]<=0:raise RuntimeError('Nonpositive computed mass eigenvalue')
            evs.extend(1/vals)
            minmass=min(minmass,float(vals[0]))
        ev=np.sort(evs)[:kmax]
        ratio=alpha*ev/(4*np.arange(1,len(ev)+1))
        i=int(np.argmin(ratio))
        return dict(symmetry=symmetry,atoms=atoms,degree=self.degree,nrad=self.nrad,
                    dimension=self.dimension,area_over_pi=alpha,best_rank=i+1,
                    eigenvalue=float(ev[i]),ratio=float(ratio[i]),
                    min_computed_mass=minmass,series_terms=len(b)),ev


def main():
    p=argparse.ArgumentParser();p.add_argument('--degree',type=int,default=40)
    p.add_argument('--nrad',type=int,default=90);p.add_argument('--kmax',type=int,default=250)
    p.add_argument('--out',default='rosettes_initial')
    args=p.parse_args();space=DiskPolynomialSpace(args.degree,args.nrad);rows=[]
    with threadpool_limits(limits=1):
        for symmetry in [3,4,5,6,8,10,12,16]:
            for a in [.25,.5,.75,.9,.97]:
                row,ev=space.mass_spectrum(symmetry,[(a,1.,0.)],args.kmax)
                # Exact single-atom hypergeometric area, evaluated independently.
                pp=2/symmetry;xx=a*a
                exact=hyp2f1(pp,pp,1,xx)+symmetry*xx*pp**2*hyp2f1(pp+1,pp+1,2,xx)
                row['area_hypergeometric_discrepancy']=abs(float(exact)-row['area_over_pi'])
                rows.append(row);Path(args.out+'.json').write_text(json.dumps(rows,indent=2))
                np.savez_compressed(f'{args.out}_m{symmetry}_a{a}.npz',eigenvalues=ev)
                print(json.dumps(row),flush=True)

if __name__=='__main__':main()
