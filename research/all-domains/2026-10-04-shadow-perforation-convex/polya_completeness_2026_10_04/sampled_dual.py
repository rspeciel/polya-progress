#!/usr/bin/env python3
"""Sampled completeness dual. Diagnostic only; no continuum certificate."""
import argparse, json, time
from pathlib import Path
import numpy as np
from scipy.optimize import linprog
from scipy.sparse import coo_matrix


def hat_add(rows, cols, vals, rr, x, multiplier, nodes, offset):
    x = np.asarray(x); multiplier=np.broadcast_to(multiplier, x.shape)
    ok=(x>=nodes[0]) & (x<=nodes[-1]) & (multiplier!=0)
    rr=rr[ok]; xx=x[ok]; mm=multiplier[ok]
    jj=np.clip(np.searchsorted(nodes,xx,side='right')-1,0,len(nodes)-2)
    frac=(xx-nodes[jj])/(nodes[jj+1]-nodes[jj])
    for ids, vv in [(jj,mm*(1-frac)),(jj+1,mm*frac)]:
        nz=(vv!=0)
        rows.extend(rr[nz]); cols.extend(offset+ids[nz]); vals.extend(vv[nz])


def hat_integrals(nodes):
    c=np.zeros(len(nodes))
    for j,(a,b) in enumerate(zip(nodes[:-1],nodes[1:])):
        c[j]+=(b-a)*(2*a+b)/3
        c[j+1]+=(b-a)*(a+2*b)/3
    return c


def run(args):
    start=time.time()
    vn=np.linspace(0,args.R,args.nv)
    wn=np.linspace(0,args.R,args.nv)
    ks=np.linspace(-args.K,args.K,args.nk)
    ss=np.unique(np.r_[np.geomspace(.01,.1,5),np.linspace(.1,1,args.ns),np.linspace(1.001,args.smax,args.ns)])
    qq=np.unique(np.r_[.0001,.001,.01,np.linspace(.025,2*args.R+2*args.K+args.smax,args.nq), vn[1:]])
    sm,qm=np.meshgrid(ss,qq,indexing='ij')
    s=sm.ravel(); q=qm.ravel(); nr=len(s); rr=np.arange(nr)
    rows=[];cols=[];vals=[]
    hat_add(rows,cols,vals,rr,q,np.ones(nr),vn,0)
    if args.gradient:
        hat_add(rows,cols,vals,rr,q,q*q/(s*s),vn,len(vn))
    base=len(vn)*(2 if args.gradient else 1)
    for j,kap in enumerate(ks):
        a=np.hypot(kap,s)
        B=np.where(kap>=0,a+kap,s*s/(a-kap))
        Bp=np.where(kap<=0,a-kap,s*s/(a+kap))
        ofs=base+j*len(wn)
        for x,fac in [(q+B,1/(2*q*a*B)),(B-q,np.where(q<B,1/(2*q*a*B),0)),(q-Bp,np.where(q>Bp,1/(2*q*a*Bp),0))]:
            hat_add(rows,cols,vals,rr,x,fac*x**3,wn,ofs)
        hat_add(rows,cols,vals,rr,q,-q*q/(s*s),wn,ofs)
    muofs=base+len(ks)*len(wn)
    muids=np.where(ss<=1)[0] if args.low_mu else np.arange(len(ss))
    for j,si in enumerate(muids):
        ix=np.arange(si*len(qq),(si+1)*len(qq))
        rows.extend(ix);cols.extend(np.full(len(qq),muofs+j));vals.extend(qq*qq-ss[si]**2)
    nvar=muofs+len(muids)
    A=coo_matrix((vals,(rows,cols)),shape=(nr,nvar)).tocsr()
    c=np.r_[np.tile(hat_integrals(vn),2 if args.gradient else 1),np.zeros(nvar-base)]
    rhs=(s<=1).astype(float)
    bounds=[(0,None)]*base+[((0 if args.positive else -args.bound),args.bound)]*(len(ks)*len(wn))+[(0,args.bound)]*len(muids)
    # Zero endpoints enforce compact continuous weights at R.
    bounds[len(vn)-1]=(0,0)
    if args.gradient: bounds[base-1]=(0,0)
    for j in range(len(ks)):
        bounds[base+j*len(wn)]=(0,0)
        bounds[base+(j+1)*len(wn)-1]=(0,0)
    print(json.dumps({'rows':nr,'variables':nvar,'nonzeros':A.nnz,'setup_seconds':time.time()-start}),flush=True)
    res=linprog(c,A_ub=-A,b_ub=-rhs,bounds=bounds,method='highs',options={'time_limit':args.seconds})
    summary={'status':int(res.status),'message':res.message,'seconds':time.time()-start,'parameters':vars(args)}
    if res.x is not None:
        summary.update(cost=float(res.fun),coefficient=float(4/res.fun),min_sampled_slack=float(np.min(A@res.x-rhs)))
        np.savez(Path(__file__).parent/(args.name+'.npz'),x=res.x,vn=vn,wn=wn,ks=ks,ss=ss,qq=qq,muids=muids)
    print(json.dumps(summary,indent=2),flush=True)
    (Path(__file__).parent/(args.name+'.json')).write_text(json.dumps(summary,indent=2))

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--R',type=float,default=4)
    p.add_argument('--K',type=float,default=3)
    p.add_argument('--smax',type=float,default=8)
    p.add_argument('--nv',type=int,default=33)
    p.add_argument('--nk',type=int,default=13)
    p.add_argument('--ns',type=int,default=21)
    p.add_argument('--nq',type=int,default=301)
    p.add_argument('--bound',type=float,default=20)
    p.add_argument('--seconds',type=float,default=90)
    p.add_argument('--name',default='coarse')
    p.add_argument('--positive',action='store_true')
    p.add_argument('--low-mu',action='store_true')
    p.add_argument('--gradient',action='store_true')
    run(p.parse_args())
