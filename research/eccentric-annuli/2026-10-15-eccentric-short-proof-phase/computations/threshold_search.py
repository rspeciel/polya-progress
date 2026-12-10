"""Diagnostic exact-rank common-phase search; no rigorous special-function enclosures."""
import os
os.environ['OPENBLAS_NUM_THREADS']='1'
import json,math,time,argparse
from pathlib import Path
import numpy as np
from scipy.special import jv,yv
HERE=Path(__file__).resolve().parent
BASE=HERE.parents[1]/'2026-10-14-eccentric-annuli-baseline/computations/certified_disk_screen_wide.json'
def run(jmax,nk):
 data=json.loads(BASE.read_text());roots=np.sort(np.array([float(z['lo']) for z in data['root_brackets'] for _ in range(z['multiplicity'])]));out=[];fail=[];tight=[];nt=0;t0=time.time()
 for j in range(4,jmax+1):
  low=2*math.sqrt(j);high=2*(j+1)*math.sqrt(j/(2*j+1))
  if high>512:raise ValueError('root catalog coverage exceeded')
  ks=np.linspace(low+1e-7,high-1e-7,nk)
  # Augment with outer or inner disk pole neighborhoods, which are natural difficult candidates.
  ro=roots[(roots>low)&(roots<high)];ri=np.sqrt(roots**2+4*j);ri=ri[(ri>low)&(ri<high)]
  extra=np.concatenate([ro,ri]);ks=np.sort(np.unique(np.concatenate([ks,extra-1e-7,extra+1e-7])))
  mus=np.sqrt(np.maximum(ks*ks-4*j,0));diff=np.searchsorted(roots,ks,side='right')-np.searchsorted(roots,mus,side='right');ix=np.flatnonzero(diff>=j)
  for ii in ix:
   k=ks[ii];mu=mus[ii];M=math.ceil(k)+2;m=np.arange(M+1);mult=np.ones(M+1,dtype=int)*2;mult[0]=1
   with np.errstate(over='ignore',divide='ignore',invalid='ignore'):
    oq=yv(m,k)/jv(m,k);iq=yv(m,mu)/jv(m,mu)
   # For a failure, omission of tail cannot hide a rescuing gain: paired tail inner<outer implies nonpositive added gain.
   good=np.isfinite(oq)&np.isfinite(iq);oq=oq[good];iq=iq[good];ww=mult[good]
   v=np.concatenate([oq,iq]);w=np.concatenate([ww,-ww]);order=np.argsort(v,kind='stable');vals=v[order];weights=w[order]
   group=np.r_[np.flatnonzero(np.diff(vals)!=0),len(vals)-1];prefix=np.cumsum(weights)[group];gain=max(0,int(np.max(prefix)))
   best=int(group[np.argmax(prefix)]);c=float(vals[best]) if best==len(vals)-1 else float((vals[best]+vals[best+1])/2)
   ans=int(diff[ii])-gain;nt+=1
   row={'rank':j,'k':float(k),'mu':float(mu),'r':float(mu/k),'disk_difference':int(diff[ii]),'finite_gain_upper_bound':gain,'optimized_bound_lower_bound':ans,'candidate_c':c}
   if ans>=j:fail.append(row);print('FAIL',row,flush=True)
   if ans==j-1 and len(tight)<100:tight.append(row)
  out.append({'rank':j,'total_points':len(ks),'phase_test_points':len(ix)})
  if j%10==0:print(j,'tests',nt,'fail',len(fail),'seconds',round(time.time()-t0,1),flush=True)
 result={'status':'floating-point diagnostic only','ranks':out,'phase_tests':nt,'failures':fail,'first_tight_cases':tight,'seconds':time.time()-t0}
 (HERE/'threshold_search.json').write_text(json.dumps(result,indent=2)+'\n')
if __name__=='__main__':
 p=argparse.ArgumentParser();p.add_argument('--jmax',type=int,default=100);p.add_argument('--nk',type=int,default=600);a=p.parse_args();run(a.jmax,a.nk)
