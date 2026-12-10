"""Six-port brick network with triangular room adjacency.
Exact rectangular Helmholtz extensions, full separated counts, finite trace
space. Tail bounds dominate the omitted rectangle DtN matrix in operator norm.
Computed inertias are exploratory floating-point quantities, not certificates.
"""
import os
os.environ.setdefault('OPENBLAS_NUM_THREADS','1')
os.environ.setdefault('OMP_NUM_THREADS','1')
import numpy as np,json,time,argparse
from dataclasses import dataclass
from comb_dtn import sine_fourier,dt_diag,dt_off,rectangle_count

@dataclass(frozen=True)
class Brick:
    a: float
    b: float
    h: float
    wh: float
    wv: float
    def validate(self):
        if not (1<self.a<2 and 0<self.b<self.h and 0<self.wh<self.b and 0<self.wv<self.a-1):
            raise ValueError('Invalid brick geometry')
    @property
    def area(self):return self.a*self.b+(2-self.a)*self.wh+2*(self.h-self.b)*self.wv


def side_coeff(length,ports,J,N):
    p=np.arange(1,N+1);k=p*np.pi/length;modes=np.arange(1,J+1)
    C=[]
    for center,width in ports:
        F=sine_fourier(k,width,modes,center)
        C.append((np.sqrt(2/length)/(2j)*(np.exp(1j*p[:,None]*np.pi/2)*F.conj()-np.exp(-1j*p[:,None]*np.pi/2)*F)).real)
    return np.concatenate(C,axis=1),k


def left_value(k2,E,L,x):
    """Solution f(0)=1,f(L)=0 evaluated at fixed points x."""
    z=k2-E;x=np.asarray(x)[None,:];ans=np.empty((len(z),x.shape[1]))
    p=z>1e-11;m=z< -1e-11;zero=~(p|m)
    r=np.sqrt(z[p])[:,None]
    ans[p]=np.exp(-r*x)*(-np.expm1(-2*r*(L-x)))/(-np.expm1(-2*r*L))
    r=np.sqrt(-z[m])[:,None];ans[m]=np.sin(r*(L-x))/np.sin(r*L)
    ans[zero]=(L-x)/L
    return ans


def normal_integral(k2,E,L,ports,J,right=False):
    """Integrals against partial-side normalized sines, by endpoint identity."""
    xs=[];ws=[];rs=[]
    for center,w in ports:
        for r in range(1,J+1):xs.append((L/2+center-w/2,L/2+center+w/2));ws.append(w);rs.append(r)
    xs=np.asarray(xs);ws=np.asarray(ws);rs=np.asarray(rs);rho=np.pi*rs/ws
    if right:
        f0=left_value(k2,E,L,L-xs[:,0]);f1=left_value(k2,E,L,L-xs[:,1])
    else:
        f0=left_value(k2,E,L,xs[:,0]);f1=left_value(k2,E,L,xs[:,1])
    den=k2[:,None]-E+rho[None,:]**2
    out=np.sqrt(2/ws)[None,:]*rho[None,:]*(f0-(-1.)**rs*f1)/den
    # Removable quotient at a port-frequency coincidence; use direct integration.
    bad=np.argwhere(abs(den)<1e-8*(1+abs(k2[:,None]-E)+rho[None,:]**2))
    if len(bad):
        nodes,weights=np.polynomial.legendre.leggauss(80)
        for n,j in bad:
            x=xs[j,0]+(nodes+1)*ws[j]/2
            f=left_value(k2[n:n+1],E,L,L-x if right else x)[0]
            out[n,j]=np.dot(weights,np.sqrt(2/ws[j])*np.sin(rho[j]*(x-xs[j,0]))*f)*ws[j]/2
    return out


def side_tail(length,normal,ports,J,N,Emax):
    k0=np.pi*(N+1)/length;total=0.
    for c,w in ports:
        rho=np.pi*np.arange(1,J+1)/w
        if max(rho)>=k0:raise ValueError('Increase cutoff for port modes')
        A=2*np.sqrt(2/w)*rho/(1-(rho/k0)**2)
        total+=np.sum(A*A)
    t=N+1;tau=1/np.tanh(normal*np.sqrt(k0*k0-Emax)/2)
    # Both opposite sides, and the largest eigenvalue of their channel DN map.
    return tau*4*length*length/np.pi**3*total*(1/t**3+1/(2*t*t))


def setup(gm,J,N,Emax):
    gm.validate();a,b=gm.a,gm.b
    hp=[(-.5,gm.wv),(.5,gm.wv)];vp=[(0.,gm.wh)]
    Ch,kx=side_coeff(a,hp,J,N);Cv,ky=side_coeff(b,vp,J,N)
    bh=side_tail(a,b,hp,J,N,Emax);bv=side_tail(b,a,vp,J,N,Emax)
    k0=ky[-1]+np.pi/b;alpha=np.sqrt(1-Emax/(k0*k0))
    rho=np.pi*np.arange(1,J+1)/gm.wh
    A=2*np.sqrt(2/gm.wh)*rho/(1-(rho/k0)**2)
    # Each adjacent block has 2J horizontal and J vertical coordinates.
    adjacent=[]
    for right in [False,True]:
        bounds=[]
        for c,w in hp:
            delta=a/2-c-w/2 if right else a/2+c-w/2
            t=alpha*delta*np.pi/b
            pref=2/np.pi*np.sqrt(w)/(N+1)*np.exp(-t*(N+1))/(-np.expm1(-t))
            pref/= -np.expm1(-2*alpha*k0*a)
            bounds.extend([pref*A]*J)
        adjacent.append(np.linalg.norm(np.array(bounds)))
    # Two horizontal ends for each vertical end; a symmetric block pair has
    # operator norm equal to the norm of its off-diagonal block.
    bc=2*sum(adjacent)
    return {'Ch':Ch,'Cv':Cv,'kx':kx,'ky':ky,'hp':hp,'parallel_tail':bh+bv,'adjacent_tail':bc,'tail':bh+bv+bc}


def core_dtn(gm,J,s,E):
    a,b=gm.a,gm.b;Ch,Cv,kx,ky=s['Ch'],s['Cv'],s['kx'],s['ky']
    # Trace order L,R,BL,BR,TL,TR. Each named port has J coordinates.
    L=slice(0,J);R=slice(J,2*J);B=slice(2*J,4*J);T=slice(4*J,6*J)
    Q=np.zeros((6*J,6*J))
    dh=Ch.T@(dt_diag(kx*kx,E,b)[:,None]*Ch);oh=Ch.T@(dt_off(kx*kx,E,b)[:,None]*Ch)
    dv=Cv.T@(dt_diag(ky*ky,E,a)[:,None]*Cv);ov=Cv.T@(dt_off(ky*ky,E,a)[:,None]*Cv)
    Q[B,B]=dh;Q[T,T]=dh;Q[B,T]=oh;Q[T,B]=oh.T
    Q[L,L]=dv;Q[R,R]=dv;Q[L,R]=ov;Q[R,L]=ov.T
    left=normal_integral(ky*ky,E,a,s['hp'],J)
    right=normal_integral(ky*ky,E,a,s['hp'],J,True)
    W=np.sqrt(2/b)*ky[:,None]*Cv
    parity=(-1.)**np.arange(1,len(ky)+1)
    for sl,integ in [(L,left),(R,right)]:
        cross=-integ.T@W;Q[B,sl]=cross;Q[sl,B]=cross.T
        cross=integ.T@(parity[:,None]*W);Q[T,sl]=cross;Q[sl,T]=cross.T
    return Q+s['tail']*np.eye(6*J)


def scan(gm,energies,J=3,N=256,g=9,shift=.371):
    s=setup(gm,J,N,max(energies));q=2*np.pi*((np.arange(g)+shift)/g-.5)
    t1,t2=np.meshgrid(q,q,indexing='ij');t1=t1.ravel();t2=t2.ravel()
    num=g*g;rows=[];r=np.arange(1,J+1)
    sls=[slice(i*J,(i+1)*J) for i in range(6)]
    pairs=[(1,0,t1,gm.wh,2-gm.a),(5,2,t2,gm.wv,gm.h-gm.b),(4,3,t2-t1,gm.wv,gm.h-gm.b)]
    rho_cover=np.pi/g*np.sqrt(.25+2.25/gm.h**2)
    for E in energies:
        core=core_dtn(gm,J,s,E);mats=np.repeat(core[None,:,:],num,axis=0).astype(complex)
        for i,j,theta,w,l in pairs:
            d=dt_diag((np.pi*r/w)**2,E,l);o=dt_off((np.pi*r/w)**2,E,l)
            mats[:,sls[i],sls[i]]+=np.diag(d);mats[:,sls[j],sls[j]]+=np.diag(d)
            block=np.exp(1j*theta)[:,None,None]*np.diag(o)[None,:,:]
            mats[:,sls[i],sls[j]]+=block;mats[:,sls[j],sls[i]]+=block.conj().transpose(0,2,1)
        ev=np.linalg.eigvalsh(mats);neg=(ev<0).sum(axis=1)
        nsep=rectangle_count(gm.a,gm.b,E)+rectangle_count(2-gm.a,gm.wh,E)+2*rectangle_count(gm.h-gm.b,gm.wv,E)
        mean=nsep+neg.mean();budget=gm.area*E/(4*np.pi)
        ratio=mean/budget;lip=4*np.pi*mean/(gm.area*(np.sqrt(E)+rho_cover)**2)
        rows.append((float(E),float(mean),float(mean-budget),float(ratio),float(lip),int(nsep),float(neg.mean()),float(np.min(abs(ev)))))
    return {'geometry':gm.__dict__,'area':gm.area,'J':J,'N':N,'g':g,'shift':shift,'rho_cover':rho_cover,
            'parallel_tail':float(s['parallel_tail']),'adjacent_tail':float(s['adjacent_tail']),
            'columns':['E','mean_count','surplus','ratio','lipschitz_ratio','separated_count','mean_interface_inertia','min_abs_DtN_eigenvalue'],'rows':rows}

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--start',type=int,default=0);p.add_argument('--stop',type=int,default=20);p.add_argument('--output',default='bricks.json');args=p.parse_args()
    rng=np.random.default_rng(1192026);geoms=[]
    for i in range(100):
        a=rng.uniform(1.18,1.96);h=rng.uniform(.65,2.3);b=h*rng.uniform(.38,.96)
        wh=b*rng.uniform(.25,.99);wv=(a-1)*rng.uniform(.25,.99)
        geoms.append(Brick(float(a),float(b),float(h),float(wh),float(wv)))
    runs=[]
    if os.path.exists(args.output):runs=json.load(open(args.output))['runs']
    t0=time.time()
    for i in range(args.start,min(args.stop,len(geoms))):
        if any(r['index']==i for r in runs):continue
        gm=geoms[i];Es=np.linspace(4.019,250.019,200)
        N=max(256,int(3*max(gm.a,gm.b)*3/min(gm.wh,gm.wv))+1)
        r=scan(gm,Es,J=3,N=N,g=9);r['index']=i;r['best_row']=max(r['rows'],key=lambda x:x[4]);runs.append(r)
        with open(args.output,'w') as f:json.dump({'runs':runs,'batch_seconds':time.time()-t0},f)
        print(i,'best raw',max(z[3] for z in r['rows']),'best lip',r['best_row'],'tail',r['parallel_tail']+r['adjacent_tail'],'geom',gm,'seconds',time.time()-t0,flush=True)
