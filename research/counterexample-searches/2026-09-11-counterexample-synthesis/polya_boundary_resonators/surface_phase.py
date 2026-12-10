"""Exploratory outgoing-DtN surface excess for periodic rectangular cavities.
An auxiliary diagnostic, not itself a bounded-domain certificate.
"""
import os
os.environ.setdefault('OPENBLAS_NUM_THREADS','1')
os.environ.setdefault('OMP_NUM_THREADS','1')
import numpy as np
from comb_dtn import Port,prepare,dt_diag,rectangle_count

def surface_scan(ports,energies,J=8,N=128,g=64,shift=.381):
    if any(p.side!=1 for p in ports):raise ValueError('all ports must lie on top')
    qgrid=2*np.pi*((np.arange(g)+shift)/g-.5)
    C,k2,_,beta,rho2,depths=prepare(1.,ports,J,N,qgrid,max(energies))
    Cstar=C.conj().transpose(0,2,1); eye=np.eye(len(rho2))
    area=sum(p.width*p.depth for p in ports); rows=[]
    for E in energies:
        d=np.sqrt((k2-E).astype(complex)).conj()
        A=np.matmul(Cstar,d[:,:,None]*C)
        tooth=np.array([dt_diag(np.array([rho]),E,h)[0] for rho,h in zip(rho2,depths)])
        A+=np.diag(tooth)+beta*eye
        ev=np.linalg.eigvals(A)
        # Dissipative eigenvalues can have zero imaginary part; real negative
        # ones have angle -pi, not +pi. Clamp positive roundoff imaginary parts.
        ev=ev.real+1j*np.minimum(ev.imag,0)
        phase=-np.angle(ev).sum(axis=1)/np.pi
        ncav=sum(rectangle_count(p.width,p.depth,E) for p in ports)
        excess=ncav+phase.mean()-area*E/(4*np.pi)-np.sqrt(E)/(4*np.pi)
        rows.append((float(E),float(excess),float(phase.mean()),int(ncav),float(phase.min()),float(phase.max())))
    return {'ports':[p.__dict__ for p in ports],'J':J,'N':N,'g':g,'shift':shift,'area_added':area,'tail_upper_norm':float(beta),
            'columns':['E','surface_excess','mean_phase','cavity_count','min_phase','max_phase'],'rows':rows}

if __name__=='__main__':
    import json,time,argparse
    p=argparse.ArgumentParser();p.add_argument('--output',default='surface_scan.json');p.add_argument('--random',type=int,default=0)
    p.add_argument('--resume',action='store_true');p.add_argument('--stop',type=int,default=100000)
    args=p.parse_args();start=time.time();runs=[]
    if args.resume and os.path.exists(args.output):runs=json.load(open(args.output))['runs']
    rng=np.random.default_rng(20260909)
    Es=np.linspace(3.137,500.137,360)
    geoms=[]
    for a in [.12,.2,.35,.5,.7,.85,.97]:
        for b in [.06,.12,.25,.5,1.,2.]:geoms.append([Port(.5,a,b)])
    for _ in range(args.random):
        a1,a2=rng.uniform(.05,.45,2); b1,b2=np.exp(rng.uniform(np.log(.04),np.log(2),2))
        geoms.append([Port(.25,a1,b1),Port(.75,a2,b2)])
    for i,ports in enumerate(geoms):
        if i<len(runs):continue
        if i>=args.stop:break
        r=surface_scan(ports,Es,J=8,N=128,g=64)
        runs.append(r);best=max(r['rows'],key=lambda x:x[1])
        with open(args.output,'w') as f:json.dump({'runs':runs,'elapsed_seconds':time.time()-start},f)
        print(i,ports,'best',best,'seconds',time.time()-start,flush=True)
