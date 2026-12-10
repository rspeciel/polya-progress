"""Independent periodic-cell polygon integration of three-strip trial functions.
Checks geometry, Bloch line-translation factors, mass, and stiffness.
Uses floating Gauss quadrature, not interval arithmetic.
"""
import json,itertools
import numpy as np
from numpy.polynomial.legendre import leggauss
from triangular_network import matrices,exact_area
h=np.sqrt(3)/2
E=np.array([[1.,0.],[.5,h],[-.5,h]])
NORM=np.column_stack([-E[:,1],E[:,0]])
BPERP=np.array([[.5,h],[-1.,0.],[-1.,0.]])
CELL=np.array([[0.,0.],[1.,0.],[1.5,h],[.5,h]])


def clip(poly,n,b):
    if len(poly)==0:return poly
    out=[]
    for p,q in zip(poly,np.roll(poly,-1,axis=0)):
        fp=n@p-b;fq=n@q-b
        if fp<=1e-13:out.append(p)
        if (fp<0<fq) or (fq<0<fp):out.append(p+fp/(fp-fq)*(q-p))
    return np.array(out).reshape(-1,2)


def region(indices,w,offset):
    p=CELL.copy();ds=[0,0,offset*h]
    for i,m in indices:
        d=ds[i]+m*h
        p=clip(p,NORM[i],d+w/2);p=clip(p,-NORM[i],-d+w/2)
    return p


def area(p):
    if len(p)<3:return 0.
    return abs(np.dot(p[:,0],np.roll(p[:,1],-1))-np.dot(p[:,1],np.roll(p[:,0],-1)))/2


def polygon_rule(p,order=22):
    z,wt=leggauss(order);z=(z+1)/2;wt=wt/2
    U,V=np.meshgrid(z,z,indexing='ij');WW=np.outer(wt,wt)
    xx=[];ww=[]
    for j in range(1,len(p)-1):
        a,b,c=p[0],p[j],p[j+1]
        det=abs(np.linalg.det(np.column_stack([b-a,c-a])))
        if det<1e-14:continue
        pts=a+U[:,:,None]*(b-a)+(1-U[:,:,None])*V[:,:,None]*(c-a)
        xx.append(pts.reshape(-1,2));ww.append((det*(1-U)*WW).ravel())
    if not xx:return np.empty((0,2)),np.empty(0)
    return np.vstack(xx),np.concatenate(ww)


def values(x,i,m,w,offset,theta1,theta2,degree,R):
    q=np.array([theta1,(theta2-.5*theta1)/h])
    theta=(E@q+np.pi)%(2*np.pi)-np.pi
    k=theta[i]+2*np.pi*np.arange(-degree,degree+1)
    rr=np.arange(1,R+1);di=(offset*h if i==2 else 0)
    trans=x@NORM[i]-di-m*h
    phase=np.exp(1j*((x@E[i])[:,None]*k + m*(q@BPERP[i]-k*(E[i]@BPERP[i]))))
    f=np.sqrt(2/w)*np.sin(np.pi*(trans[:,None]/w+.5)*rr)
    df=np.sqrt(2/w)*np.cos(np.pi*(trans[:,None]/w+.5)*rr)*(np.pi*rr/w)
    v=(phase[:,:,None]*f[:,None,:]).reshape(len(x),-1)
    dv=(phase[:,:,None]*df[:,None,:]).reshape(len(x),-1)
    long=v*(1j*np.repeat(k,R))
    gx=long*E[i,0]+dv*NORM[i,0];gy=long*E[i,1]+dv*NORM[i,1]
    return v,gx,gy


def independent(w,offset,t1,t2,degree=1,R=2):
    d=(2*degree+1)*R;M=np.zeros((3*d,3*d),complex);K=M.copy()
    for i in range(3):
        for j in range(i,3):
            mm=np.zeros((d,d),complex);kk=mm.copy()
            inds=[(m,m) for m in range(-2,3)] if i==j else itertools.product(range(-2,3),repeat=2)
            for mi,mj in inds:
                p=region([(i,mi),(j,mj)],w,offset)
                if area(p)<1e-13:continue
                x,wt=polygon_rule(p)
                f,fx,fy=values(x,i,mi,w,offset,t1,t2,degree,R)
                g,gx,gy=values(x,j,mj,w,offset,t1,t2,degree,R)
                mm+=f.conj().T@(wt[:,None]*g)
                kk+=fx.conj().T@(wt[:,None]*gx)+fy.conj().T@(wt[:,None]*gy)
            M[i*d:(i+1)*d,j*d:(j+1)*d]=mm
            K[i*d:(i+1)*d,j*d:(j+1)*d]=kk
            if i!=j:
                M[j*d:(j+1)*d,i*d:(i+1)*d]=mm.conj().T
                K[j*d:(j+1)*d,i*d:(i+1)*d]=kk.conj().T
    return K,M


def independent_area(w,offset):
    ans=0.
    for num in [1,2,3]:
        sign=1 if num%2 else -1
        for families in itertools.combinations(range(3),num):
            for ms in itertools.product(range(-2,3),repeat=num):
                ans+=sign*area(region(list(zip(families,ms)),w,offset))
    return ans

if __name__=='__main__':
    out=[]
    for w,off,t1,t2 in [(.2,0.,.41,1.37),(.37,.25,2.13,-1.11),(.5,.5,-2.16,.73),(.8,.5,.17,2.31)]:
        K,M=matrices(w,t1,t2,1,2,off);KD,MD=independent(w,off,t1,t2)
        out.append({'w':w,'offset':off,'theta1':t1,'theta2':t2,
                    'area_formula':exact_area(w,off),'area_polygon':independent_area(w,off),
                    'max_mass_error':float(np.max(abs(M-MD))),
                    'max_stiffness_error':float(np.max(abs(K-KD)))})
    print(json.dumps(out,indent=2))
