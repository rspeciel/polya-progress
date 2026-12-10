"""Independent tensor-Gauss integration check; numerical, not a certificate."""
import json
import numpy as np
from numpy.polynomial.legendre import leggauss
from scipy.linalg import eigvalsh
from strip_network import matrices

def direct(w,qx,qy,N,R,order=40):
    z,t=leggauss(order)
    rects=[(-w/2,w/2,-w/2,w/2),(-.5,-w/2,-w/2,w/2),
           (w/2,.5,-w/2,w/2),(-w/2,w/2,-.5,-w/2),
           (-w/2,w/2,w/2,.5)]
    ns=np.arange(-N,N+1);rs=np.arange(1,R+1)
    k=2*np.pi*ns+qx;l=2*np.pi*ns+qy
    dim=2*len(ns)*R;M=np.zeros((dim,dim),complex);K=M.copy()
    for a,b,c,d in rects:
        x=np.repeat((a+b)/2+(b-a)*z/2,order)
        y=np.tile((c+d)/2+(d-c)*z/2,order)
        wt=np.outer(t,t).ravel()*(b-a)*(d-c)/4
        ex=np.exp(1j*x[:,None]*k);ey=np.exp(1j*y[:,None]*l)
        sy=np.sqrt(2/w)*np.sin(np.pi*(y[:,None]/w+.5)*rs)
        sx=np.sqrt(2/w)*np.sin(np.pi*(x[:,None]/w+.5)*rs)
        dy=np.sqrt(2/w)*np.cos(np.pi*(y[:,None]/w+.5)*rs)*(np.pi*rs/w)
        dx=np.sqrt(2/w)*np.cos(np.pi*(x[:,None]/w+.5)*rs)*(np.pi*rs/w)
        sy*= (abs(y[:,None])<w/2);dy*= (abs(y[:,None])<w/2)
        sx*= (abs(x[:,None])<w/2);dx*= (abs(x[:,None])<w/2)
        h=(ex[:,:,None]*sy[:,None,:]).reshape(len(x),-1)
        v=(ey[:,:,None]*sx[:,None,:]).reshape(len(x),-1)
        hx=h*(1j*np.repeat(k,R));hy=(ex[:,:,None]*dy[:,None,:]).reshape(len(x),-1)
        vx=(ey[:,:,None]*dx[:,None,:]).reshape(len(x),-1);vy=v*(1j*np.repeat(l,R))
        f=np.hstack([h,v]);fx=np.hstack([hx,vx]);fy=np.hstack([hy,vy])
        M+=f.conj().T@(wt[:,None]*f)
        K+=fx.conj().T@(wt[:,None]*fx)+fy.conj().T@(wt[:,None]*fy)
    return K,M

if __name__=='__main__':
    results=[]
    for w,qx,qy in [(0.37,0.41,1.83),(0.8,1.11,2.46),(0.9,0,0)]:
        K,M=matrices(w,qx,qy,2,3);KD,MD=direct(w,qx,qy,2,3)
        res={'w':w,'qx':qx,'qy':qy,'N':2,'R':3,
             'max_mass_error':float(np.max(abs(M-MD))),
             'max_stiffness_error':float(np.max(abs(K-KD))),
             'min_mass_eigenvalue':float(eigvalsh(M)[0])}
        results.append(res)
    print(json.dumps(results,indent=2))
