#!/usr/bin/env python3
"""Reproducible floating-point diagnostics; not interval certificates.
All infinite-tail and spectral-index assertions are proved in RESULT.md.
Uses only the Python standard library and writes JSON to standard output.
"""
import math,json
P=math.pi

def eig(a):
 a=[r[:] for r in a]; n=len(a)
 for it in range(max(1,80*n*n)):
  if n<2: break
  p,q=max(((i,j) for i in range(n) for j in range(i+1,n)),key=lambda ij:abs(a[ij[0]][ij[1]]))
  if abs(a[p][q])<1e-13:break
  t=(a[q][q]-a[p][p])/(2*a[p][q]);t=math.copysign(1,t)/(abs(t)+math.sqrt(1+t*t));c=1/math.sqrt(1+t*t);s=t*c
  app=a[p][p];aqq=a[q][q];apq=a[p][q]
  a[p][p]=app-t*apq;a[q][q]=aqq+t*apq;a[p][q]=a[q][p]=0
  for k in range(n):
   if k not in (p,q):
    v,w=a[k][p],a[k][q];a[k][p]=a[p][k]=c*v-s*w;a[k][q]=a[q][k]=s*v+c*w
 return sorted((a[i][i] for i in range(n)),reverse=True)

def dint(k,phase,lo,hi):
 if abs(k)<1e-12:return (hi-lo)*math.cos(phase)
 return (math.sin(k*hi+phase)-math.sin(k*lo+phase))/k

def gram(a,b,lo,hi):
 w,x,m=a;v,y,n=b;ka=m*P/w;kb=n*P/v
 return (dint(ka-kb,-ka*x+kb*y,lo,hi)-dint(ka+kb,-ka*x-kb*y,lo,hi))/math.sqrt(w*v)

def dt(l,w,n,e):
 z=(n/w)**2-e
 if abs(z)<1e-12:return 1/l
 if z>0:
  k=P*math.sqrt(z);return k/math.tanh(l*k)
 p=P*math.sqrt(-z)
 if abs(math.sin(l*p))<1e-10:raise ValueError('pole')
 return p/math.tan(l*p)

def cnt(l,w,e,mix=False):
 total=0
 for n in range(1,int(w*math.sqrt(e))+1):
  x=l*math.sqrt(max(0,e-(n/w)**2));total+=max(0,math.ceil(x-(.5 if mix else 1)-1e-10))
 return total

def calc(l1,w1,b1,l2,w2,b2,e,K=2):
 lo=max(b1,b2);hi=min(b1+w1,b2+w2)
 c=[dt(l1,w1,K+1,e),dt(l2,w2,K+1,e)];C=sum(c); modes=[];bs=[];ds=[]
 if min(c)<=0:raise ValueError('bad cutoff')
 for j,(l,w,b) in enumerate(((l1,w1,b1),(l2,w2,b2))):
  for n in range(1,K+1):
   d=dt(l,w,n,e); modes.append((w,b,n));ds.append(d);bs.append(max(0,c[j]-d))
 G=[[gram(a,b,lo,hi) for b in modes] for a in modes]
 H=[[math.sqrt(bs[i]*bs[j])*G[i][j]/C for j in range(2*K)] for i in range(2*K)]
 ev=eig(H);D=cnt(l1,w1,e)+cnt(l2,w2,e);N=cnt(l1,w1,e,True)+cnt(l2,w2,e,True);budget=(l1*w1+l2*w2)*e*P/4
 return dict(params=[l1,w1,b1,l2,w2,b2,e],area=(l1*w1+l2*w2),weyl=budget,pieces=D,mixed=N,index_upper=sum(x>1+1e-10 for x in ev),eig=ev,tail=c,d=ds,b=bs,gram=G,matrix=H)


def main():
 import random,platform
 checks={}
 # Independent elementary controls for overlap integration, inertia, and counts.
 assert max(abs(gram((1,0,m),(1,0,n),0,1)-(m==n)) for m in range(1,5) for n in range(1,5))<1e-12
 assert max(abs(x-y) for x,y in zip(eig([[2,1],[1,2]]),[3,1]))<1e-12
 assert cnt(.25,1,5,True)==0  # Strict convention at a mixed threshold.
 assert cnt(.25,1,5.0001,True)==1
 checks['elementary_controls']='passed'
 cases={
  'short_resonance_aligned':(.25,1,0,.5,.5,0,5),
  'short_resonance_offset':(.25,1,0,.5,.5,.25,5),
  'short_resonance_above':(.25,1,0,.5,.5,.25,5.1),
  'two_channels_unequal_lengths':(.25,1,0,.6,.8,.1,8.5),
  'two_channels_equal_lengths_control':(.75,1,0,.75,.95,0,5.2),
 }
 selected={name:calc(*params) for name,params in cases.items()}
 # Equal-width/full-edge controls compare every multiplier with exact rectangle counts.
 equal_controls=[]
 for l1,l2,e in [(.37,.64,2.3),(.75,.41,5.3),(1.2,.9,8.3)]:
  actual=cnt(l1+l2,1,e)-cnt(l1,1,e)-cnt(l2,1,e)
  diagonal=sum(dt(l1,1,n,e)+dt(l2,1,n,e)<0 for n in (1,2))
  assert actual==diagonal
  r=calc(l1,1,0,l2,1,0,e)
  assert actual<=r['index_upper']
  equal_controls.append({'parameters':[l1,l2,e],'exact_interface_index':actual,'capped_index_upper':r['index_upper']})
 # Fixed seed and exact declared ranges make all samples reproducible.
 rng=random.Random(20260908); failures=[]; mixed_failures=0; pole_skips=0; smallest_budget_slack=None
 for it in range(30000):
  w=rng.uniform(.15,1); l1=10**rng.uniform(-1.5,.7); l2=10**rng.uniform(-1.5,.7); b=rng.uniform(-w,1); e=rng.uniform(1,9)
  try:r=calc(l1,1,0,l2,w,b,e)
  except ValueError:pole_skips+=1;continue
  mixed_failures+=r['mixed']>r['weyl']
  slack=r['weyl']-r['pieces']-r['index_upper']
  if smallest_budget_slack is None or slack<smallest_budget_slack:smallest_budget_slack=slack
  if slack<0:failures.append(r)
 pole_cases=[]
 for delta in [.1,.03,.01]:
  w=1-delta**2;p2=P*math.sqrt(2-w**-2);l1=(P+delta)/P;l2=(P-delta-delta**2)/p2
  d1=dt(l1,1,1,2);d2=dt(l2,w,1,2);c1=dt(l1,1,2,2);c2=dt(l2,w,2,2)
  r=gram((1,0,1),(1,0,1),0,w);h=gram((1,0,1),(w,0,1),0,w)
  norm=(math.sqrt(max(0,(r+1)**2-4*h*h))+1-r)/2
  pole_cases.append({'delta':delta,'parameters':[l1,1,0,l2,w,0,2],'first_multipliers':[d1,d2],
   'positive_tail_baselines':[c1,c2],'projection_difference_norm':norm,
   'exact_form_lower_bound_diagnostic':min(c1+c2,d1+d2)-abs(d1-c1)*norm,
   'capped_test_upper_bounds':{str(M):dt(l1,1,M+1,2)+d2 for M in [2,4,8,16]}})
 print(json.dumps({'evidence':'floating-point diagnostics only; no numerical certification or continuum exclusion',
  'python':platform.python_version(),'controls':checks,'selected_cases':selected,'equal_width_controls':equal_controls,
  'random_scan':{'seed':20260908,'samples':30000,'ranges':{'w2':[.15,1],'log10_lengths':[-1.5,.7],'offset':['-w2',1],'e':[1,9]},
  'skipped_near_poles':pole_skips,'mixed_comparison_failures':mixed_failures,'capped_area_failures':failures,'minimum_capped_budget_slack':smallest_budget_slack},
  'opposite_pole_cases':pole_cases},indent=2))

if __name__=='__main__':main()
