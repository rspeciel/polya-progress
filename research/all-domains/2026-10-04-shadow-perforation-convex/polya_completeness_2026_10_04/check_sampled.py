#!/usr/bin/env python3
"""Off-grid diagnostics for the sampled dual, not interval verification."""
import argparse,json
from pathlib import Path
import numpy as np

def value(path,s,q):
    z=np.load(path)
    info=json.loads(path.with_suffix('.json').read_text())['parameters']
    vn,wn,ks,ss,muids=[z[k] for k in ['vn','wn','ks','ss','muids']]
    x=z['x']; n=len(vn); base=n*(2 if info.get('gradient',False) else 1)
    def interp(y,xx,nodes=wn):
        return np.interp(xx,nodes,y,left=0,right=0)
    s,q=np.broadcast_arrays(s,q)
    val=interp(x[:n],q,vn)
    if base==2*n: val=val+q*q/(s*s)*interp(x[n:base],q,vn)
    for j,kap in enumerate(ks):
        a=np.hypot(s,kap)
        B=a+kap if kap>=0 else s*s/(a-kap)
        Bp=a-kap if kap<=0 else s*s/(a+kap)
        w=x[base+j*len(wn):base+(j+1)*len(wn)]
        vp=q+B; vm=B-q; vv=q-Bp
        val=val+(vp**3*interp(w,vp)+np.where(vm>0,vm**3*interp(w,vm),0))/(2*q*a*B)
        val=val+np.where(vv>0,vv**3*interp(w,vv),0)/(2*q*a*Bp)
        val=val-q*q/(s*s)*interp(w,q)
    muf=x[base+len(ks)*len(wn):]
    mu=np.interp(s,ss[muids],muf,left=muf[0],right=(0 if info['low_mu'] else muf[-1]))
    val=val+mu*(q*q-s*s)-(s<=1)
    return val

def main():
    p=argparse.ArgumentParser();p.add_argument('name');args=p.parse_args()
    path=Path(__file__).parent/(args.name+'.npz')
    s=np.unique(np.r_[np.geomspace(1e-5,.1,30),np.linspace(.1,1,401),1.000001,np.linspace(1.01,15,400)])
    q=np.unique(np.r_[np.geomspace(1e-5,.1,20),np.linspace(.1,25,1801)])
    v=value(path,s[:,None],q[None,:])
    loc=np.unravel_index(np.argmin(v),v.shape)
    result={'min_off_grid_slack':float(v[loc]),'s':float(s[loc[0]]),'q':float(q[loc[1]]),'points':int(v.size),'failed_points':int((v < -1e-7).sum())}
    for a,b in [(0,1),(1,8),(8,15)]:
        mask=(s>a)&(s<=b); vm=v[mask]; idx=np.unravel_index(np.argmin(vm),vm.shape)
        result[f's_{a}_{b}']={'slack':float(vm[idx]),'s':float(s[mask][idx[0]]),'q':float(q[idx[1]])}
    path.with_name(args.name+'_check.json').write_text(json.dumps(result,indent=2));print(json.dumps(result,indent=2))
if __name__=='__main__':main()
