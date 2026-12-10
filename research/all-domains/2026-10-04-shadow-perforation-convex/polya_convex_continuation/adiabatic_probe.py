"""Floating local-strip diagnostic for slowly varying convex profiles.
The local Bergman approximation is a heuristic here, not a proved theorem.
Profiles are plateaus followed by a linear taper to a prescribed end width.
"""
import json
from pathlib import Path
import numpy as np
from scipy.interpolate import PchipInterpolator
from numpy.polynomial.legendre import leggauss

base=Path(__file__).parent
raw=json.loads((base/'strip_probe.json').read_text())['rows']
zs=np.array([1.0]+[x['z'] for x in raw])
bs=np.array([0.0]+[x['B'] for x in raw])
interp=PchipInterpolator(zs,bs,extrapolate=False)
gx,gw=leggauss(128)

def integral(z,a):
    # Width uniformly distributed in [a,1]. Break at each transverse threshold.
    breaks=sorted(set([a,1.0]+[n/z for n in range(1,int(z)+1) if a<n/z<1]))
    vals=np.zeros(4)
    for lo,hi in zip(breaks,breaks[1:]):
        w=(hi-lo)/2*gx+(hi+lo)/2
        weights=(hi-lo)/2*gw
        t=z*w
        n=np.arange(1,int(z)+1)[:,None]
        q=np.sqrt(np.maximum(t*t-n*n,0.0))
        N=q.sum(axis=0)/w
        S=(np.pi**2*(n*n*q+q**3/3).sum(axis=0))/w**3
        B=np.zeros_like(w);mask=t>=1
        B[mask]=interp(t[mask])/w[mask]
        vals+=np.array([weights@N,weights@S,weights@B,weights@w])
    return vals/(1-a)

def one(z):
    ns=np.arange(1,int(z)+1);q=np.sqrt(np.maximum(z*z-ns*ns,0))
    return np.array([q.sum(),np.pi**2*np.sum(ns*ns*q+q**3/3),float(interp(z)),1.0])

rows=[]
for z in np.unique(np.r_[np.linspace(1.025,9.95,180),np.arange(2,10)+.25]):
  rect=one(z)
  for a in np.linspace(0,.95,20):
    wedge=integral(z,a)
    for frac in np.linspace(0,1,21):
      N,S,B,A=frac*rect+(1-frac)*wedge
      E=(np.pi*z)**2
      # Compute shifted cut independently from the existing strip cut interpolation.
      # For now focus on the exact unweighted cut/mean candidate.
      r=S/(N*E);delta=2*r-1
      if delta>0 and N>0:
        rows.append(dict(z=float(z),end_width=float(a),plateau_fraction=float(frac),r=float(r),t=float(A*E/(4*np.pi*N)),B_mean_ratio=float(B/N*(1+2*delta)/(2*delta))))
minrow=min(rows,key=lambda x:x['B_mean_ratio'])
out={'status':'heuristic local-strip floating diagnostic','tested_cases':len(rows),'minimum':minrow,'smallest':sorted(rows,key=lambda x:x['B_mean_ratio'])[:40]}
(base/'adiabatic_probe.json').write_text(json.dumps(out,indent=2))
print(json.dumps(out,indent=2))
