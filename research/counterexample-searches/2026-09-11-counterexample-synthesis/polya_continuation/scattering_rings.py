"""Cyclic symmetry reduction and upper-half-plane phase tracking for disk rings.
All values remain floating-point diagnostics, not rigorous enclosures.
"""
import argparse,json,time
from pathlib import Path
import numpy as np
from scipy.special import jve,hankel1e,hankel1
from threadpoolctl import threadpool_limits
from scattering_clusters import complex_det


class Ring:
    def __init__(self,count,gap,order):
        self.count=count;self.gap=gap;self.order=order
        self.radius=(2+gap)/(2*np.sin(np.pi/count))
        self.m=np.arange(-order,order+1)
        self.diff=self.m[None,:]-self.m[:,None]
        self.alldiff=np.arange(-2*order,2*order+1)
        self.rot=[]; self.dist=[]
        for j in range(1,count):
            alpha=2*np.pi*j/count
            z=self.radius*(1-np.exp(1j*alpha))
            self.dist.append(abs(z))
            self.rot.append(np.exp(1j*self.diff*np.angle(z)-1j*self.m[None,:]*alpha))
        self.characters=np.exp(2j*np.pi*np.arange(count)[:,None]*np.arange(1,count)[None,:]/count)

    def sector_arguments(self,z):
        jj=jve(self.m,z);hh=hankel1e(self.m,z)
        b=[]
        cache={}
        for d,rot in zip(self.dist,self.rot):
            key=round(d,12)
            if key not in cache:cache[key]=hankel1e(self.alldiff,z*d)
            expo=np.exp(-z.imag*(d-2)+1j*z.real*(d-1))
            b.append(jj[:,None]*cache[key][self.diff+2*self.order]/hh[None,:]*rot*expo)
        b=np.array(b)
        sectors=np.eye(len(self.m))[None,:,:]+np.einsum('lj,jmn->lmn',self.characters,b)
        signs,logs=np.linalg.slogdet(sectors)
        return np.angle(signs),logs

    def vertical(self,s,steps=80):
        heights=np.r_[np.geomspace(25/self.gap,1e-7,steps),0.]
        aa=np.array([self.sector_arguments(s+1j*h)[0] for h in heights])
        phases=np.unwrap(aa,axis=0)
        jump=np.max(np.abs(np.diff(phases,axis=0)))
        return float(np.sum(phases[-1])/np.pi),float(jump)


def main():
    p=argparse.ArgumentParser()
    p.add_argument('--n',type=int,default=6);p.add_argument('--gap',type=float,default=.05)
    p.add_argument('--order',type=int,default=24);p.add_argument('--step',type=float,default=.05)
    p.add_argument('--max',type=float,default=8);p.add_argument('--steps',type=int,default=70)
    args=p.parse_args()
    ring=Ring(args.n,args.gap,args.order)
    fs=np.unique(np.r_[np.geomspace(.02,.2,35),np.arange(.2,args.max+args.step/2,args.step)])
    h=hankel1(np.arange(args.order+1)[None,:],fs[:,None])
    delta=np.unwrap(np.angle(h),axis=0)+np.pi/2
    disk=(delta[:,0]+2*delta[:,1:].sum(axis=1))/np.pi
    interaction=[]; jumps=[]; refinements=[]
    with threadpool_limits(limits=1):
        for s in fs:
            v,j=ring.vertical(float(s),args.steps)
            if j>1.5:
                v2,j2=ring.vertical(float(s),2*args.steps)
                refinements.append(dict(s=float(s),coarse=v,fine=v2,coarse_jump=j,fine_jump=j2))
                v,j=v2,j2
            interaction.append(v);jumps.append(j)
        ii=np.array(interaction); phase=args.n*disk+ii
        budget=args.n*fs**2/4; deficit=phase-budget;ratio=phase/budget
        valid=fs>=.5; inds=np.where(valid)[0];i=inds[np.argmin(ratio[valid])]
        checks=[]
        centers=ring.radius*np.c_[np.cos(2*np.pi*np.arange(args.n)/args.n),np.sin(2*np.pi*np.arange(args.n)/args.n)]
        for z in [.7,3.2,5.+.3j]:
            aa,_=ring.sector_arguments(z)
            full,_=complex_det(z,centers,np.ones(args.n),args.order)
            err=abs(np.angle(np.exp(1j*(aa.sum()-full))))
            checks.append(dict(z=str(z),sector_full_phase_error=float(err)))
        row=dict(count=args.n,gap=args.gap,ring_radius=ring.radius,order=args.order,frequency_step=args.step,
                 vertical_steps=args.steps,max_vertical_step=max(jumps),min_ratio=float(ratio[i]),frequency=float(fs[i]),
                 min_deficit_above_point5=float(deficit[valid].min()),
                 interaction_range=[float(ii.min()),float(ii.max())],sector_checks=checks,refinements=refinements)
        stem=f'ring{args.n}_gap{args.gap}_vertical_m{args.order}'
        Path(stem+'.json').write_text(json.dumps(row,indent=2))
        np.savez_compressed(stem+'.npz',frequency=fs,phase=phase,independent_phase=args.n*disk,
                            interaction=ii,deficit=deficit,ratio=ratio,vertical_jumps=jumps)
        print(json.dumps(row),flush=True)

if __name__=='__main__':main()
