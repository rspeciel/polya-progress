import argparse,json
from pathlib import Path
import numpy as np
from strip_network import matrices,phase_grid
from stable_ritz import stable_spectrum

def scan(w,N,R,g,emax,cut):
    area=2*w-w*w;ev=[];weights=[];stats=[]
    for qx,qy,mult in phase_grid(g):
        K,M=matrices(w,qx,qy,N,R)
        eig,stat=stable_spectrum(K,M,emax,cut)
        ev.extend(eig);weights.extend([mult]*len(eig));stats.append(stat)
    ev=np.array(ev);weights=np.array(weights);ix=np.argsort(ev)
    ev=ev[ix];weights=weights[ix]
    idx=np.r_[np.nonzero(np.diff(ev)!=0)[0],len(ev)-1]
    e=ev[idx];occ=np.cumsum(weights)[idx]/g**2
    ratio=4*np.pi*occ/(area*e);i=int(np.argmax(ratio))
    return {'w':w,'N':N,'R':R,'g':g,'area':area,'emax':emax,'mass_cut':cut,
            'nominal_dimension':2*(2*N+1)*R,
            'min_retained_dimension':min(s['retained'] for s in stats),
            'max_retained_dimension':max(s['retained'] for s in stats),
            'max_mass_orthogonality_error':max(s['mass_orthogonality_error'] for s in stats),
            'max_ratio':float(ratio[i]),'energy':float(e[i]),'occupation':float(occ[i]),
            'surplus':float(occ[i]-area*e[i]/(4*np.pi)),'phase_solves':len(stats)}

if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('--widths',type=float,nargs='+',required=True)
    ap.add_argument('--N',type=int,default=6);ap.add_argument('--R',type=int,default=8)
    ap.add_argument('--g',type=int,default=12);ap.add_argument('--emax',type=float,default=300)
    ap.add_argument('--cut',type=float,default=1e-7);ap.add_argument('--out',type=Path,required=True)
    a=ap.parse_args();out=[]
    for w in a.widths:
        res=scan(w,a.N,a.R,a.g,a.emax,a.cut);out.append(res);print(json.dumps(res),flush=True)
        a.out.write_text(json.dumps(out,indent=2)+'\n')
