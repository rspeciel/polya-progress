#!/usr/bin/env python3
"""Refine a sampled full-spectrum completeness dual. All outputs diagnostic."""
import argparse,json,time,warnings
from pathlib import Path
import numpy as np
from scipy.optimize import linprog
from scipy.sparse import coo_matrix
from sampled_dual import hat_add,hat_integrals

ROOT=Path(__file__).parent

def matrix(s,q,vn,wn,ks,mn):
    s,q=np.broadcast_arrays(s,q);s=s.ravel();q=q.ravel();nr=len(s);rr=np.arange(nr)
    rows=[];cols=[];vals=[];base=2*len(vn)
    hat_add(rows,cols,vals,rr,q,np.ones(nr),vn,0)
    hat_add(rows,cols,vals,rr,q,q*q/(s*s),vn,len(vn))
    for j,kap in enumerate(ks):
        a=np.hypot(s,kap)
        B=a+kap if kap>=0 else s*s/(a-kap)
        Bp=a-kap if kap<=0 else s*s/(a+kap)
        ofs=base+j*len(wn)
        for vv,fac in [(q+B,1/(2*q*a*B)),(B-q,np.where(q<B,1/(2*q*a*B),0)),(q-Bp,np.where(q>Bp,1/(2*q*a*Bp),0))]:
            hat_add(rows,cols,vals,rr,vv,fac*vv**3,wn,ofs)
        hat_add(rows,cols,vals,rr,q,-q*q/(s*s),wn,ofs)
    muofs=base+len(ks)*len(wn)
    hat_add(rows,cols,vals,rr,s,q*q-s*s,mn,muofs)
    return coo_matrix((vals,(rows,cols)),shape=(nr,muofs+len(mn))).tocsr()

def evaluate(x,s,q,vn,wn,ks,mn,normalized=False):
    s,q=np.broadcast_arrays(s,q);n=len(vn);base=2*n
    def ip(y,v,nodes=wn):return np.interp(v,nodes,y,left=0,right=0)
    val=ip(x[:n],q,vn)+q*q/(s*s)*ip(x[n:base],q,vn)
    for j,kap in enumerate(ks):
        a=np.hypot(s,kap); B=a+kap if kap>=0 else s*s/(a-kap); Bp=a-kap if kap<=0 else s*s/(a+kap)
        w=x[base+j*len(wn):base+(j+1)*len(wn)]
        vp=q+B;vm=B-q;vv=q-Bp
        val+=(vp**3*ip(w,vp)+np.where(vm>0,vm**3*ip(w,vm),0))/(2*q*a*B)
        val+=np.where(vv>0,vv**3*ip(w,vv),0)/(2*q*a*Bp)-q*q/(s*s)*ip(w,q)
    val+=ip(x[base+len(ks)*len(wn):],s,mn)*(q*q-s*s)-(s<=1)
    return val*(q/(1+q)) if normalized else val

def main():
    p=argparse.ArgumentParser();p.add_argument('--name',default='adaptive_signed');p.add_argument('--rounds',type=int,default=5);p.add_argument('--positive',action='store_true');p.add_argument('--seconds',type=float,default=60);p.add_argument('--method',choices=['highs','highs-ipm'],default='highs-ipm');p.add_argument('--nv',type=int,default=33);p.add_argument('--ns',type=int,default=21);p.add_argument('--nq',type=int,default=121);p.add_argument('--nk',type=int,default=13);args=p.parse_args()
    vn=wn=np.linspace(0,4,args.nv);ks=np.linspace(-3,3,args.nk)
    mn=np.unique(np.r_[0,np.geomspace(.01,.1,5),np.linspace(.1,1,args.ns),1.001,np.linspace(1.1,8,args.ns*2)])
    ss=np.unique(np.r_[np.geomspace(.001,.1,8),mn[1:],np.linspace(8.05,16,20)])
    qq=np.unique(np.r_[.0001,.001,.01,np.linspace(.025,6,args.nq),np.linspace(6.05,24,45),vn[1:]])
    sm,qm=np.meshgrid(ss,qq,indexing='ij');points=np.c_[sm.ravel(),qm.ravel()]
    # Resolve the q -> 0 coefficient around all possible weight knots.
    scross=[]
    for kap in ks:
        vv=wn;zz=vv*(vv-2*kap);scross.extend(np.sqrt(zz[zz>0]))
    ssmall=np.unique(np.r_[np.linspace(.001,16,1601),scross]);points=np.r_[points,np.c_[ssmall,np.full(len(ssmall),1e-5)]]
    n=len(vn);base=2*n;muofs=base+len(ks)*len(wn);nvar=muofs+len(mn)
    c=np.r_[hat_integrals(vn),hat_integrals(vn),np.zeros(nvar-base)]
    bounds=[(0,20)]*base+[((0 if args.positive else -20),20)]*(len(ks)*len(wn))+[(0,20)]*len(mn)
    bounds[n-1]=bounds[base-1]=(0,0)
    for j in range(len(ks)):bounds[base+j*len(wn)]=bounds[base+(j+1)*len(wn)-1]=(0,0)
    bounds[-1]=(0,0)
    # Independent validation includes more high-energy rows than optimization.
    sv=np.unique(np.r_[np.geomspace(1e-5,.1,30),np.linspace(.1,1,241),1.000001,np.linspace(1.01,20,401),scross])
    qv=np.unique(np.r_[np.geomspace(1e-5,.1,20),np.linspace(.1,30,901),vn[1:]])
    svv,qvv=np.meshgrid(sv,qv,indexing='ij')
    history=[]
    for it in range(args.rounds):
        t=time.time();points=np.unique(points,axis=0);s,q=points.T
        A=matrix(s,q,vn,wn,ks,mn);rhs=(s<=1).astype(float)
        scale=q/(1+q);A=A.multiply(scale[:,None]).tocsr();rhs=rhs*scale
        print(json.dumps({'round':it,'constraints':len(s),'variables':nvar,'nnz':A.nnz}),flush=True)
        with warnings.catch_warnings():
            warnings.simplefilter('ignore')
            res=linprog(c,A_ub=-A,b_ub=-rhs,bounds=bounds,method=args.method,options={'time_limit':args.seconds,'threads':1,'dual_feasibility_tolerance':1e-8,'primal_feasibility_tolerance':1e-8})
        out={'round':it,'status':int(res.status),'message':res.message,'solve_seconds':time.time()-t}
        if res.x is None:
            history.append(out);print(json.dumps(out),flush=True);break
        out['cost']=float(res.fun);out['coefficient']=float(4/res.fun);out['sampled_min_scaled_slack']=float(np.min(A@res.x-rhs))
        ev=evaluate(res.x,svv,qvv,vn,wn,ks,mn,True)
        ix=np.unravel_index(np.argmin(ev),ev.shape)
        out['off_grid_scaled_min']=float(ev[ix]);out['off_grid_location']=[float(svv[ix]),float(qvv[ix])];out['failed_validation_points']=int((ev < -1e-7).sum())
        history.append(out);print(json.dumps(out),flush=True)
        np.savez(ROOT/(args.name+f'_r{it}.npz'),x=res.x,vn=vn,wn=wn,ks=ks,mn=mn,points=points)
        (ROOT/(args.name+'.json')).write_text(json.dumps({'parameters':vars(args),'history':history},indent=2))
        # Add the worst point in every validation s row and q column, plus a diverse grid of local minima.
        add=[]
        for i in range(len(sv)):
            js=np.argpartition(ev[i],min(3,len(qv)-1))[:3]
            for j in js:
                if ev[i,j]<-1e-7:add.append([sv[i],qv[j]])
        for j in range(len(qv)):
            i=np.argmin(ev[:,j])
            if ev[i,j]<-1e-7:add.append([sv[i],qv[j]])
        if not add:break
        points=np.r_[points,np.array(add)]
    (ROOT/(args.name+'.json')).write_text(json.dumps({'parameters':vars(args),'history':history},indent=2))
if __name__=='__main__':main()
