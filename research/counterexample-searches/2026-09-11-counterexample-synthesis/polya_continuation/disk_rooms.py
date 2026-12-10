"""Conforming Bloch Ritz spaces from all disk eigenfunctions below a cutoff.

All overlap integrals have their exact integral definitions in this code; the
executed Gaussian quadrature and generalized eigenvalues are exploratory.
"""
from __future__ import annotations
import argparse
import json
from pathlib import Path
import numpy as np
from numpy.polynomial.legendre import leggauss
from scipy.special import jn_zeros, jv, jvp
from scipy.linalg import eigh, eigvalsh
from threadpoolctl import threadpool_limits


def disk_modes(cutoff):
    data=[]
    for m in range(int(np.ceil(cutoff))+1):
        zeros=jn_zeros(m,int(np.ceil(cutoff/np.pi))+2)
        for z in zeros[zeros<cutoff]:
            for signed in ([0] if m==0 else [-m,m]):
                data.append((float(z),signed))
    data.sort()
    return np.array([x[0] for x in data]),np.array([x[1] for x in data],dtype=int)


def modes_at(x,y,radius,roots,orders):
    r=np.hypot(x,y); theta=np.arctan2(y,x)
    am=np.abs(orders)
    norm=1/(np.sqrt(np.pi)*radius*np.abs(jv(am+1,roots)))
    z=r[:,None]*roots[None,:]/radius
    phase=np.exp(1j*theta[:,None]*orders[None,:])*norm[None,:]
    val=jv(am[None,:],z)*phase
    radial=jvp(am[None,:],z)*(roots/radius)[None,:]*phase
    angular=1j*orders[None,:]*val/r[:,None]
    dx=np.cos(theta)[:,None]*radial-np.sin(theta)[:,None]*angular
    dy=np.sin(theta)[:,None]*radial+np.cos(theta)[:,None]*angular
    return val,dx,dy


def lens_rule(radius,distance,nq):
    if distance>=2*radius:
        return np.array([]),np.array([]),np.array([])
    nodes,weights=leggauss(nq)
    a=np.arccos(distance/(2*radius))
    t=(nodes+1)*a/2; tw=weights*a/2
    x0=radius*np.cos(t[:,None])*np.ones((1,nq))
    y0=radius*np.sin(t[:,None])*nodes[None,:]
    w0=radius**2*np.sin(t[:,None])**2*tw[:,None]*weights[None,:]
    return np.r_[x0.ravel(),(distance-x0).ravel()],np.r_[y0.ravel(),y0.ravel()],np.r_[w0.ravel(),w0.ravel()]


def overlap(radius,distance,roots,orders,nq=32):
    x,y,w=lens_rule(radius,distance,nq)
    u,ux,uy=modes_at(x,y,radius,roots,orders)
    v,vx,vy=modes_at(x-distance,y,radius,roots,orders)
    mass=u.conj().T@(w[:,None]*v)
    stiff=ux.conj().T@(w[:,None]*vx)+uy.conj().T@(w[:,None]*vy)
    return mass,stiff


def clip_polygon(poly,norm,bound):
    out=[]
    for p,q in zip(poly,np.roll(poly,-1,axis=0)):
        fp=np.dot(norm,p)-bound; fq=np.dot(norm,q)-bound
        pin=fp<=1e-12; qin=fq<=1e-12
        if pin: out.append(p)
        if pin!=qin: out.append(p+(q-p)*fp/(fp-fq))
    return np.asarray(out)


def voronoi_polygons(lattice,centers):
    polygons=[]
    for ci in centers:
        poly=np.array([[-10.,-10.],[10.,-10.],[10.,10.],[-10.,10.]])
        for a in range(-3,4):
            for b in range(-3,4):
                for cj in centers:
                    d=cj+lattice@np.array([a,b])-ci
                    if np.linalg.norm(d)>1e-10:
                        poly=clip_polygon(poly,d,np.dot(d,d)/2)
        polygons.append(poly)
    return polygons


def circle_polygon_area(poly,radius):
    area=0.
    for p,q in zip(poly,np.roll(poly,-1,axis=0)):
        v=q-p; aa=np.dot(v,v); bb=2*np.dot(p,v); cc=np.dot(p,p)-radius**2
        cuts=[0.,1.]
        disc=bb*bb-4*aa*cc
        if aa>0 and disc>0:
            cuts += [float(t) for t in [(-bb-np.sqrt(disc))/(2*aa),(-bb+np.sqrt(disc))/(2*aa)] if 0<t<1]
        cuts.sort()
        for lo,hi in zip(cuts[:-1],cuts[1:]):
            u=p+lo*v; z=p+hi*v; mid=(u+z)/2
            cross=u[0]*z[1]-u[1]*z[0]
            if np.dot(mid,mid)<=radius**2*(1+1e-13):
                area+=cross/2
            else:
                area+=radius**2*np.arctan2(cross,np.dot(u,z))/2
    return float(area)


def geometry(kind,angle=60.):
    if kind=='rhombic':
        a=np.deg2rad(angle)
        return np.array([[1.,np.cos(a)],[0.,np.sin(a)]]),np.array([[0.,0.]])
    if kind=='kagome':
        return np.array([[2.,1.],[0.,np.sqrt(3)]]),np.array([[0.,0.],[1.,0.],[.5,np.sqrt(3)/2]])
    raise ValueError(kind)


class DiskRooms:
    def __init__(self,lattice,centers,radius,cutoff=20.,nq=32):
        self.lattice=lattice; self.centers=centers; self.radius=radius
        self.roots,self.orders=disk_modes(cutoff)
        self.dm=len(self.roots); self.dim=self.dm*len(centers)
        self.eigen=self.roots**2/radius**2
        self.area=sum(circle_polygon_area(v,radius) for v in voronoi_polygons(lattice,centers))
        self.neighbors=[]; self.cache={}
        delta=self.orders[None,:]-self.orders[:,None]
        for i,ci in enumerate(centers):
            for j,cj in enumerate(centers):
                for a in range(-2,3):
                    for b in range(-2,3):
                        if i==j and a==b==0: continue
                        d=cj+lattice@np.array([a,b])-ci
                        dist=np.linalg.norm(d)
                        if dist<2*radius-1e-12:
                            key=round(float(dist),10)
                            if key not in self.cache:
                                self.cache[key]=overlap(radius,dist,self.roots,self.orders,nq)
                            mm,kk=self.cache[key]
                            rot=np.exp(1j*delta*np.arctan2(d[1],d[0]))
                            self.neighbors.append((i,j,a,b,mm*rot,kk*rot))

    def matrices(self,theta):
        m=np.eye(self.dim,dtype=complex)
        k=np.diag(np.tile(self.eigen,len(self.centers))).astype(complex)
        for i,j,a,b,mm,kk in self.neighbors:
            phase=np.exp(1j*(a*theta[0]+b*theta[1]))
            si=slice(i*self.dm,(i+1)*self.dm); sj=slice(j*self.dm,(j+1)*self.dm)
            m[si,sj]+=phase*mm
            k[si,sj]+=phase*kk
        herr=max(np.linalg.norm(m-m.conj().T,np.inf),np.linalg.norm(k-k.conj().T,np.inf))
        if herr>1e-7: raise RuntimeError(f'Hermitian error {herr}')
        return (m+m.conj().T)/2,(k+k.conj().T)/2

    def eigs(self,theta,emax):
        m,k=self.matrices(theta)
        mm,u=eigh(m)
        good=mm>1e-9
        if not good.all():
            w=u[:,good]/np.sqrt(mm[good])[None,:]
            mk=w.conj().T@m@w; kk=w.conj().T@k@w
            ev=eigvalsh((kk+kk.conj().T)/2,(mk+mk.conj().T)/2,subset_by_value=(-1e-7,emax+50))
        else:
            ev=eigvalsh(k,m,subset_by_value=(-1e-7,emax+50))
        if len(ev) and ev[0]<-1e-7: raise RuntimeError('Negative Ritz value')
        return ev,int(good.sum()),float(mm[0])


def scan(model,g,emax):
    spectra=[]; dims=[]; mins=[]
    for i in range(g):
        for j in range(g):
            theta=2*np.pi*(np.array([i+.5,j+.5])/g-.5)
            ev,d,mi=model.eigs(theta,emax)
            spectra.append(ev); dims.append(d); mins.append(mi)
    allvals=np.sort(np.concatenate(spectra))
    allvals=allvals[(allvals>1e-7)&(allvals<=emax)]
    ratios=4*np.pi*np.arange(1,len(allvals)+1)/(g*g*model.area*allvals)
    idx=int(np.argmax(ratios))
    en=float(allvals[idx]); count=(idx+1)/(g*g)
    return dict(area=model.area,dimension=model.dim,retained_dimension=[min(dims),max(dims)],min_mass_eig=min(mins),
                energy=en,mean_count=count,ratio=float(ratios[idx]),surplus=count-model.area*en/(4*np.pi)),spectra


def main():
    p=argparse.ArgumentParser()
    p.add_argument('--cutoff',type=float,default=20)
    p.add_argument('--nq',type=int,default=32)
    p.add_argument('--g',type=int,default=8)
    p.add_argument('--emax',type=float,default=300)
    p.add_argument('--out',default='room_scan')
    args=p.parse_args()
    specs=[]
    for angle in [60.,75.,90.]:
        cover=1/(2*np.cos(np.deg2rad(angle)/2))
        for frac in [.15,.45,.75,.95]:
            specs.append(('rhombic',angle,.5+frac*(cover-.5)))
    for radius in [.52,.56,.62,.72,.82,.92,.97]:
        specs.append(('kagome',60.,radius))
    rows=[]
    with threadpool_limits(limits=1):
        for kind,angle,radius in specs:
            lattice,centers=geometry(kind,angle)
            model=DiskRooms(lattice,centers,radius,args.cutoff,args.nq)
            row,spectra=scan(model,args.g,args.emax)
            row.update(kind=kind,angle=angle,radius=radius,cutoff=args.cutoff,nq=args.nq,g=args.g,emax=args.emax)
            rows.append(row)
            print(json.dumps(row),flush=True)
            Path(args.out+'.json').write_text(json.dumps(rows,indent=2))
            # Save all computed eigenvalues, padded by NaN above the requested window.
            lengths=np.array([len(x) for x in spectra]); padded=np.full((len(spectra),lengths.max()),np.nan)
            for l,ev in enumerate(spectra): padded[l,:len(ev)]=ev
            stem=f'{args.out}_{kind}_a{angle:g}_r{radius:.8f}'
            np.savez_compressed(stem+'.npz',spectra=padded,lengths=lengths,lattice=lattice,centers=centers,roots=model.roots,orders=model.orders)

if __name__=='__main__':main()
