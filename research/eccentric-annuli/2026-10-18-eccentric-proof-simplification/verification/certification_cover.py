from certification_interval import I,D,data,screen,PI
from certification_diag import data as fdata
import math,time,json,sys
from pathlib import Path
BASE=Path(__file__).resolve().parent
K=int(sys.argv[1]);outpath=str(BASE/('certification_cover_'+str(K)+'.jsonl'))
T=time.time();total=0;diskcells=0;phasecells=0;minmargin=1e100;maxdepth=0
out=open(outpath,'w')

def proposed(j,u,v):
 k=2*math.sqrt(j/(1-float(v)**2));mu=float(u)*k
 B,a,C=fdata(k);BB,b,CC=fdata(mu) if mu else (0, __import__('numpy').array([0j]),0)
 if C-CC<j:return True
 import numpy as np
 co=np.correlate(a,b,'full')
 L=np.vdot(a,a).real+np.vdot(b,b).real-2*max(0,co.real.max())
 margin=L-3*math.pi*(B-BB-j)
 return margin>0.5

for j in range(3,(K*K+3)//4):
 rlim=(1-I(4*j)/(K*K)).sqrt().hi
 rc=(I(8*j)/(8*j+9)).hi
 v0=min(rlim,rc)
 stack=[(D(0),v0,0)];nj=0
 while stack:
  u,v,depth=stack.pop()
  assert depth<60
  if proposed(j,u,v):
   k=(I(4*j)/(1-I(v)*v)).sqrt().hi
   mu=(I(u)*k).lo if u else D(0)
   A=data(str(k));B=data(str(mu));diff=A['D']-B['D']
   if diff<j:
    cert={'j':j,'u':str(u),'v':str(v),'k':str(k),'mu':str(mu),'method':'disk','count_difference':diff}
    diskcells+=1
   else:
    result=screen(k,mu,j)
    if result['margin'].lo<=0:
     cert=None
    else:
     cert={'j':j,'u':str(u),'v':str(v),'k':str(k),'mu':str(mu),'method':'phase','margin_lower':str(result['margin'].lo),'L_lower':str(result['L'].lo),'excess_upper':str(result['excess'].hi),'M':result['M']}
     minmargin=min(minmargin,float(result['margin'].lo));phasecells+=1
   if cert:
    out.write(json.dumps(cert)+'\n');out.flush();total+=1;nj+=1;maxdepth=max(maxdepth,depth)
    continue
  mid=(u+v)/2
  stack.append((mid,v,depth+1));stack.append((u,mid,depth+1))
 print('rank',j,'cells',nj,'total',total,'disk',diskcells,'phase',phasecells,'minmargin',minmargin,'maxdepth',maxdepth,'seconds',time.time()-T,flush=True)
out.close()
print('COMPLETE',K,total,diskcells,phasecells,minmargin,maxdepth,time.time()-T,flush=True)
