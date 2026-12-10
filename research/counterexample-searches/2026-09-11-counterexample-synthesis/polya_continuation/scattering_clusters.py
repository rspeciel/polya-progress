"""Exploratory coherent disk clusters, with a vertical-path phase cross-check."""
import argparse,json
from pathlib import Path
import numpy as np
from scipy.special import jv,hankel1,jve,hankel1e
from threadpoolctl import threadpool_limits
from scattering import sweep


def complex_det(z,centers,radii,order):
    m=np.arange(-order,order+1); n=len(m); size=n*len(centers)
    a=np.eye(size,dtype=complex)
    diff=m[None,:]-m[:,None]
    jj=[jve(m,z*r) for r in radii]
    hh=[hankel1e(m,z*r) for r in radii]
    cache={}
    alldiff=np.arange(-2*order,2*order+1)
    for i,c in enumerate(centers):
        for j,d in enumerate(centers):
            if i==j:continue
            v=complex(*(c-d)); dist=abs(v)
            expo=np.exp(-z.imag*(dist-radii[i]-radii[j])+1j*z.real*(dist-radii[j]))
            key=round(dist,12)
            if key not in cache:cache[key]=hankel1e(alldiff,z*dist)
            block=jj[i][:,None]*cache[key][diff+2*order]*np.exp(1j*diff*np.angle(v))/hh[j][None,:]*expo
            a[i*n:(i+1)*n,j*n:(j+1)*n]=block
    sign,ab=np.linalg.slogdet(a)
    return np.angle(sign),ab


def vertical_phase(s,centers,radii,order,steps=180):
    gap=min(np.linalg.norm(centers[i]-centers[j])-radii[i]-radii[j]
            for i in range(len(centers)) for j in range(i))
    top=25/gap
    heights=np.r_[np.geomspace(top,1e-7,steps),0.]
    args=np.array([complex_det(s+1j*y,centers,radii,order)[0] for y in heights])
    phase=np.unwrap(args)
    return float(phase[-1]/np.pi),float(np.max(np.abs(np.diff(phase))))


def configs():
    for n in [3,4,6,8]:
        for gap in [.05,.3]:
            d=2+gap; radius=d/(2*np.sin(np.pi/n))
            ang=np.arange(n)*2*np.pi/n
            yield f'ring{n}_gap{gap}',radius*np.c_[np.cos(ang),np.sin(ang)],np.ones(n)
    # An asymmetric chain: a different coherence geometry without an enclosed pocket.
    yield 'bent_chain4',np.array([[0.,0.],[2.05,0.],[3.1,1.9],[1.4,3.3]]),np.ones(4)


def main():
    p=argparse.ArgumentParser();p.add_argument('--name',default='ring3_gap0.05')
    p.add_argument('--order',type=int,default=24);p.add_argument('--step',type=float,default=.05)
    p.add_argument('--max',type=float,default=8.)
    args=p.parse_args()
    name,cs,rr=next(x for x in configs() if x[0]==args.name)
    freq=np.unique(np.r_[np.geomspace(.02,.2,35),np.arange(.2,args.max+args.step/2,args.step)])
    with threadpool_limits(limits=1):
        result=sweep(cs,rr,freq,args.order)
        valid=freq>=.5; indices=np.where(valid)[0]; j=indices[np.argmin(result['ratio'][valid])]
        check=[]
        # Explicit branch checks near the best ratio and representative frequencies.
        for s in np.unique(np.r_[freq[j],1.,3.,5.,args.max]):
            i=int(np.argmin(abs(freq-s)))
            v,jump=vertical_phase(float(freq[i]),cs,rr,args.order,100)
            check.append(dict(s=float(freq[i]),frequency_path_phase=float(result['interaction'][i]),
                              vertical_path_phase=v,vertical_max_step=jump))
        row=dict(name=name,centers=cs.tolist(),radii=rr.tolist(),order=args.order,step=args.step,
                 min_ratio=float(result['ratio'][j]),frequency=float(freq[j]),
                 min_deficit_above_point5=float(result['deficit'][valid].min()),
                 interaction_range=[float(result['interaction'].min()),float(result['interaction'].max())],checks=check)
        Path(f'{name}_m{args.order}.json').write_text(json.dumps(row,indent=2))
        np.savez_compressed(f'{name}_m{args.order}.npz',**result)
        print(json.dumps(row),flush=True)

if __name__=='__main__':main()
