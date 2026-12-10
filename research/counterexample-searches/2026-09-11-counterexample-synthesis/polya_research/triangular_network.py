"""Exact strip-basis matrices for triangular and displaced strip networks.

The lattice vectors are (1,0), (1/2,sqrt(3)/2); h=sqrt(3)/2.  There are
three strip directions, at angles 0, pi/3, 2*pi/3, with 0<w<h.  The first
two normal offsets are zero; the third is offset*h.  Offset=0 gives the
aligned triangular network; offset=1/2 gives the Kagome-type network.
Each pair overlaps in one parallelogram per cell.  Area is computed by
inclusion-exclusion, including all triple intersections.  No collar
approximation is used.  exact_area() is a floating-point evaluation of an
exact geometric formula, not an interval enclosure.

All spectral calculations here are floating point and mass filtered.
"""
import argparse,json
from pathlib import Path
import numpy as np
from strip_network import sine_transform
from stable_ritz import stable_spectrum


def matrices(w,theta1,theta2,N,R,offset=0.0):
    h=np.sqrt(3)/2
    if not (0<w<h):
        raise ValueError('Require 0 < w < sqrt(3)/2.')
    directions=np.array([[1.,0.],[.5,h],[-.5,h]])
    normals=np.column_stack([-directions[:,1],directions[:,0]])
    offsets=np.array([0.,0.,offset*h])
    theta=np.array([theta1,theta2,theta2-theta1])
    theta=(theta+np.pi)%(2*np.pi)-np.pi
    ns=np.arange(-N,N+1);rs=np.arange(1,R+1)
    wave=theta[:,None]+2*np.pi*ns[None,:]
    d=len(ns)*R
    M=np.eye(3*d,dtype=complex);K=np.zeros_like(M)
    for i in range(3):
        K[i*d:(i+1)*d,i*d:(i+1)*d]=np.diag((wave[i,:,None]**2+(np.pi*rs/w)**2).ravel())
    for i in range(3):
        for j in range(i+1,3):
            ang=(j-i)*np.pi/3;c=np.cos(ang);s=np.sin(ang)
            ki=wave[i][:,None];kj=wave[j][None,:]
            A=(kj-c*ki)/s;B=(ki-c*kj)/s
            # F_i has axes n,m,r; F_j axes n,m,s.
            Fi=sine_transform(A,rs,w)
            Fj=sine_transform(B,rs,w)
            block=(Fi.transpose(0,2,1)[:,:,:,None]*Fj[:,None,:,:]/s).reshape(d,d)
            center=np.linalg.solve(normals[[i,j],:],offsets[[i,j]])
            zi=float(directions[i]@center);zj=float(directions[j]@center)
            block*=np.exp(1j*(kj*zj-ki*zi))[:,None,:,None].repeat(R,axis=1).repeat(R,axis=3).reshape(d,d)
            coeff=(ki*ki+kj*kj-2*c*ki*kj)/(s*s)
            kb=(coeff[:,None,:,None]*block.reshape(len(ns),R,len(ns),R)).reshape(d,d)
            M[i*d:(i+1)*d,j*d:(j+1)*d]=block
            M[j*d:(j+1)*d,i*d:(i+1)*d]=block.conj().T
            K[i*d:(i+1)*d,j*d:(j+1)*d]=kb
            K[j*d:(j+1)*d,i*d:(i+1)*d]=kb.conj().T
    return K,M


def exact_area(w,offset):
    if not (0 < w < np.sqrt(3)/2 and 0 <= offset <= 0.5):
        raise ValueError('Area formula implementation requires 0<w<h and 0<=offset<=0.5.')
    h=np.sqrt(3)/2;delta=offset*h
    def cdf(z):
        if z<=-w:return 0.0
        if z<=0:return 0.5*(z+w)**2
        if z<w:return w*w-0.5*(w-z)**2
        return w*w
    triple=sum(cdf(delta+m*h+w/2)-cdf(delta+m*h-w/2) for m in range(-3,4))/h
    return 3*w-3*w*w/h+triple


def scan(w,N,R,g,emax,cut,shift=0.5,offset=0.0,store=None):
    area=exact_area(w,offset)
    ev=[];stats=[];spectra=[];phases=[]
    theta=2*np.pi*((np.arange(g)+shift)/g-.5)
    for t1 in theta:
        for t2 in theta:
            K,M=matrices(w,t1,t2,N,R,offset)
            eig,stat=stable_spectrum(K,M,emax,cut)
            ev.extend(eig);stats.append(stat);spectra.append(eig);phases.append([t1,t2])
    if store is not None:
        store=Path(store);store.parent.mkdir(parents=True,exist_ok=True)
        arr=np.full((len(spectra),max(map(len,spectra),default=0)),np.nan)
        for i,e in enumerate(spectra):arr[i,:len(e)]=e
        np.savez_compressed(store,phases=np.array(phases),ritz_values=arr,
                            retained_dimensions=np.array([s['retained'] for s in stats]),
                            w=w,offset=offset,N=N,R=R,g=g,emax=emax,mass_cut=cut,shift=shift,area=area)
    ev=np.sort(np.array(ev))
    if len(ev)==0:
        return {'w':w,'offset':offset,'N':N,'R':R,'g':g,'shift':shift,'area':area,'emax':emax,
                'mass_cut':cut,'empty':True,'max_ratio':0.0,'energy':None,
                'occupation':0.0,'phase_solves':len(stats),
                'nominal_dimension':3*(2*N+1)*R,
                'min_retained_dimension':min(s['retained'] for s in stats),
                'max_retained_dimension':max(s['retained'] for s in stats)}
    ix=np.r_[np.nonzero(np.diff(ev)!=0)[0],len(ev)-1]
    energy=ev[ix];occ=(ix+1)/g**2
    ratio=4*np.pi*occ/(area*energy);best=int(np.argmax(ratio))
    return {'w':w,'offset':offset,'N':N,'R':R,'g':g,'shift':shift,'area':area,'emax':emax,'mass_cut':cut,
            'nominal_dimension':3*(2*N+1)*R,
            'min_retained_dimension':min(s['retained'] for s in stats),
            'max_retained_dimension':max(s['retained'] for s in stats),
            'max_mass_orthogonality_error':max(s['mass_orthogonality_error'] for s in stats),
            'max_ratio':float(ratio[best]),'energy':float(energy[best]),
            'occupation':float(occ[best]),
            'surplus':float(occ[best]-area*energy[best]/(4*np.pi)),
            'phase_solves':len(stats)}

if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('--widths',type=float,nargs='+',required=True)
    ap.add_argument('--N',type=int,default=4);ap.add_argument('--R',type=int,default=5)
    ap.add_argument('--g',type=int,default=12);ap.add_argument('--emax',type=float,default=300)
    ap.add_argument('--cut',type=float,default=1e-7);ap.add_argument('--shift',type=float,default=.5)
    ap.add_argument('--offset',type=float,default=0.0);ap.add_argument('--store',type=Path);ap.add_argument('--out',type=Path,required=True)
    a=ap.parse_args();out=[]
    for w in a.widths:
        store=(a.store / ('w_'+str(w).replace('.','p')+'.npz')) if a.store else None
        res=scan(w,a.N,a.R,a.g,a.emax,a.cut,a.shift,a.offset,store);out.append(res);print(json.dumps(res),flush=True)
        a.out.write_text(json.dumps(out,indent=2)+'\n')
