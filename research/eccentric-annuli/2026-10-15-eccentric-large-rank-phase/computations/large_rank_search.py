#!/usr/bin/env python3
"""Diagnostic large-rank common-phase search using angular phase unwrapping.
No root catalog and no certified special-function or omitted-tail decisions.
"""
import os
for v in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','VECLIB_MAXIMUM_THREADS'):os.environ[v]='1'
import math,json,time,argparse
from pathlib import Path
import numpy as np
from scipy.special import jv,yv
HERE=Path(__file__).resolve().parent

def phase_b(t,M):
 m=np.arange(M+1);J=jv(m,t);Y=yv(m,t)
 # overflow Y in very far forbidden modes just gives the limiting phase -pi/2
 raw=np.arctan2(Y,J);raw=np.where(np.isfinite(raw),raw,-np.pi/2)
 theta=np.unwrap(raw[::-1])[::-1]
 # The top order has 0<b<1/2 and J>0,Y<0, fixing the branch uniquely.
 assert J[-1]>=0 and Y[-1]<0
 assert abs(theta[-1]+np.pi/2)<.001
 assert np.max(np.abs(np.diff(theta)))<np.pi*.6
 return theta/np.pi+.5

def test(k,delta):
 j=round((2*k*delta-delta*delta)/4)
 k=2*j/delta+delta/2;mu=k-delta
 assert j>=4 and mu>0
 M=math.ceil(k+20*k**(1/3)+50)
 bo=phase_b(k,M);bi=phase_b(mu,M)
 assert np.min(bo-bi)>-1e-8
 D=int(np.dot(np.floor(bo)-np.floor(bi),np.r_[1,np.full(M,2)]))
 # Phase-floor breakpoints η=1-frac b. At η=0 the count is D.
 fo=bo-np.floor(bo);fi=bi-np.floor(bi)
 vals=np.r_[1-fo,1-fi];w=np.r_[1,np.full(M,2)]
 change=np.r_[w,-w];idx=np.argsort(vals,kind='stable');vals=vals[idx];change=change[idx]
 starts=np.r_[True,vals[1:]!=vals[:-1]]
 cc=np.add.reduceat(change,np.flatnonzero(starts));vv=vals[starts]
 counts=D+np.cumsum(cc)
 # Exclude η=1 and roundoff-zero phase tails.
 eligible=(vv>1e-10)&(vv<1-1e-10)
 minimum=min(D,int(counts[eligible].min()))
 best=int(np.argmin(np.where(eligible,counts,10**18)))
 eta=float((vv[best]+vv[best+1])/2) if best+1<len(vv) else 0.
 return {'rank':int(j),'k':k,'mu':mu,'delta':delta,'delta_over_sqrt_k':delta/math.sqrt(k),'radius':mu/k,'M':M,'disk_difference':D,'minimum':minimum,'slack':j-minimum,'eta':eta}

def run(samples=1000):
 rng=np.random.default_rng(15102026);tic=time.time();rows=[];worst=None
 for q in range(samples):
  # Include transition δ~sqrt(k) and small/large multiples.
  k=10**rng.uniform(2.8,4.4);delta=math.sqrt(k)*10**rng.uniform(-1.5,1.)
  if delta<1.42 or delta>.8*k:continue
  v=test(k,delta);rows.append(v)
  if worst is None or v['slack']/math.sqrt(v['k'])<worst['slack']/math.sqrt(worst['k']):worst=v;print('worst',q,v,'seconds',round(time.time()-tic,2),flush=True)
  if v['slack']<=0:print('FAILURE CANDIDATE',v,flush=True);break
 out={'status':'ordinary floating point diagnostic; angular phase unwrapping and finite angular sweep, no rigorous tail/root certificate','seed':15102026,'samples_requested':samples,'tests':len(rows),'elapsed_seconds':time.time()-tic,'worst_normalized_slack':worst,'rows':rows}
 (HERE/'large_rank_search.json').write_text(json.dumps(out,indent=2)+'\n')
if __name__=='__main__':
 p=argparse.ArgumentParser();p.add_argument('--samples',type=int,default=1000);a=p.parse_args();run(a.samples)
