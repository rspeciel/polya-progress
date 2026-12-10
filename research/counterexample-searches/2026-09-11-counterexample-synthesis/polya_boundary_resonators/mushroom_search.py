"""Rectangular chambers behind narrower necks: exact threshold-action model.
Interior room and core Fourier sums have explicit positive tail bounds.
The computed inertias and phase averages remain floating-point diagnostics.
"""
import os
os.environ.setdefault('OPENBLAS_NUM_THREADS','1')
os.environ.setdefault('OMP_NUM_THREADS','1')
import numpy as np,json,time,argparse
from dataclasses import dataclass
from comb_dtn import Port,prepare,sine_fourier,dt_diag,dt_off,rectangle_count,strip_count,strip_ids

@dataclass(frozen=True)
class Mushroom:
    center: float
    neck_width: float
    neck_height: float
    room_width: float
    room_height: float
    offset: float=0.
    side: int=1


def room_setup(m,J,N,Emax):
    a=m.neck_width;w=m.room_width;d=m.room_height
    modes=np.arange(1,J+1);p=np.arange(1,N+1);k=p*np.pi/w
    F=sine_fourier(k,a,modes,-m.offset)
    C=(np.sqrt(2/w)/(2j)*(np.exp(1j*p[:,None]*np.pi/2)*F.conj()-np.exp(-1j*p[:,None]*np.pi/2)*F)).real
    k0=np.pi*(N+1)/w;rho=np.pi*modes/a
    if rho.max()>=k0:raise ValueError('Fourier cutoff too small')
    A=2*np.sqrt(2/a)*rho/(1-(rho/k0)**2)
    tau=1/np.tanh(d*np.sqrt(k0*k0-Emax))
    t=N+1
    beta=tau*2*w*w/np.pi**3*np.sum(A*A)*(1/t**3+1/(2*t*t))
    return C,k*k,beta


def search(H,ms,energies,J=5,N=96,g=32,surface=False,shift=.347):
    if surface and any(m.side!=1 for m in ms):raise ValueError('surface mode: top only')
    ps=[Port(m.center,m.neck_width,m.neck_height,m.side) for m in ms]
    qgrid=2*np.pi*((np.arange(g)+shift)/g-.5)
    C,k2,same,beta,rho2,depths=prepare(H,ps,J,N,qgrid,max(energies))
    Cstar=C.conj().transpose(0,2,1);R=[room_setup(m,J,3*N,max(energies)) for m in ms]
    outer=J*len(ms);size=2*outer;eye=np.eye(J)
    added=sum(m.neck_width*m.neck_height+m.room_width*m.room_height for m in ms)
    area=H+added;rows=[]
    for E in energies:
        d=np.sqrt((k2-E).astype(complex)).conj() if surface else dt_diag(k2,E,H)
        base=np.matmul(Cstar,d[:,:,None]*C)
        if not np.all(same):
            base2=np.matmul(Cstar,dt_off(k2,E,H)[:,:,None]*C)
            base=np.where(same,base,base2)
        matrices=np.zeros((g,size,size),complex)
        matrices[:,:outer,:outer]=base+beta*np.eye(outer)
        for j,m in enumerate(ms):
            sl=slice(j*J,(j+1)*J);tl=slice(outer+j*J,outer+(j+1)*J)
            rr=rho2[sl]
            diag=dt_diag(rr,E,m.neck_height);off=dt_off(rr,E,m.neck_height)
            rc,rk,rbeta=R[j]
            room=rc.T@(dt_diag(rk,E,m.room_height)[:,None]*rc)+rbeta*eye
            matrices[:,sl,sl]+=np.diag(diag)
            matrices[:,tl,tl]=room+np.diag(diag)
            matrices[:,sl,tl]=np.diag(off);matrices[:,tl,sl]=np.diag(off)
        nsep=sum(rectangle_count(m.neck_width,m.neck_height,E)+rectangle_count(m.room_width,m.room_height,E) for m in ms)
        if surface:
            ev=np.linalg.eigvals(matrices);ev=ev.real+1j*np.minimum(ev.imag,0)
            phase=-np.angle(ev).sum(axis=1)/np.pi
            ex=nsep+phase.mean()-added*E/(4*np.pi)-np.sqrt(E)/(4*np.pi)
            rows.append((float(E),float(ex),float(phase.mean()),int(nsep),float(phase.min()),float(phase.max())))
        else:
            ev=np.linalg.eigvalsh(matrices);neg=(ev<0).sum(axis=1)
            nb=np.array([strip_count(q,H,E) for q in qgrid]);counts=nb+nsep+neg
            avg=counts.mean();ex=avg-area*E/(4*np.pi)
            ratio=4*np.pi*avg/(area*E);lip=4*np.pi*avg/(area*(np.sqrt(E)+np.pi/g)**2)
            rows.append((float(E),float(avg),float(ex),float(ratio),float(lip),int(nsep),float(neg.mean()),float(np.min(abs(ev)))))
    return {'H':H,'mushrooms':[m.__dict__ for m in ms],'surface':surface,'J':J,'N_base':N,'N_room':3*N,'g':g,'shift':shift,
            'area':area,'area_added':added,'base_tail_bound':float(beta),'room_tail_bounds':[float(r[2]) for r in R],
            'columns':(['E','surface_excess','mean_phase','separated_cavity_count','min_phase','max_phase'] if surface else ['E','mean_count','surplus','ratio','lipschitz_ratio','separated_cavity_count','mean_interface_inertia','min_abs_DtN_eigenvalue']), 'rows':rows}

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--start',type=int,default=0);p.add_argument('--stop',type=int,default=20);p.add_argument('--surface',action='store_true');p.add_argument('--output',default='mushrooms.json')
    args=p.parse_args();rng=np.random.default_rng(5312026);geoms=[]
    for i in range(80):
        H=np.exp(rng.uniform(np.log(.06),np.log(2)))
        ms=[]
        for side in ([1] if args.surface else [1,0]):
            w=rng.uniform(.4,.98);a=w*rng.uniform(.12,.85);d=np.exp(rng.uniform(np.log(.1),np.log(1.5)));b=np.exp(rng.uniform(np.log(.03),np.log(.6)))
            off=rng.uniform(-1,1)*(w-a)/2
            ms.append(Mushroom(.5 if side else float(rng.uniform(0,.5)),float(a),float(b),float(w),float(d),float(off),side))
        geoms.append((float(H),ms))
    results=[]
    if os.path.exists(args.output):results=json.load(open(args.output))['runs']
    t0=time.time()
    for i in range(args.start,min(args.stop,len(geoms))):
        if any(r['index']==i for r in results):continue
        H,ms=geoms[i];Es=np.linspace(5.071,500.071,240)
        r=search(H,ms,Es,J=5,N=128,g=32,surface=args.surface);r['index']=i
        best=max(r['rows'],key=lambda x:x[1] if args.surface else x[4]);r['best_row']=best
        results.append(r)
        with open(args.output,'w') as f:json.dump({'runs':results,'batch_seconds':time.time()-t0},f)
        print(i,'best',best,'H',H,'mushrooms',ms,'seconds',time.time()-t0,flush=True)
