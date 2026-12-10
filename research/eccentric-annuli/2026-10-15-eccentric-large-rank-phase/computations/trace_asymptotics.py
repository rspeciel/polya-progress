#!/usr/bin/env python3
"""Diagnostic for finite harmonic trace asymptotics; not rigorous enclosures."""
import json,math
from pathlib import Path
import numpy as np
from scipy.special import jv,yv
HERE=Path(__file__).resolve().parent

def traces(t):
 M=math.ceil(t+20*t**(1/3)+50);m=np.arange(M+1);w=np.r_[1,np.full(M,2)]
 J=jv(m,t);Y=yv(m,t);z=-(J+1j*Y)/(J-1j*Y)
 out=[]
 for n in (1,2,3):
  S=np.dot(z**n-1,w)
  orbit=0j
  for ell in range(1,n//2+1):
   angle=np.pi*ell/n;mult=1 if 2*ell==n else 2
   orbit+=mult*np.sqrt(np.pi*t*np.sin(angle)/n)*np.exp(1j*(2*n*t*np.sin(angle)+n*np.pi/2+np.pi/4))
  error=S+2*t-orbit
  out.append({'n':n,'S':[float(S.real),float(S.imag)],'predicted_orbit':[float(orbit.real),float(orbit.imag)],'error':[float(error.real),float(error.imag)],'abs_error_over_cuberoot_t':float(abs(error)/t**(1/3)),'abs_error_over_sqrt_t':float(abs(error)/math.sqrt(t))})
 return {'t':t,'M':M,'traces':out}
rows=[traces(t) for t in (100.,300.,1000.,3000.,10000.,30000.,100000.)]
(HERE/'trace_asymptotics.json').write_text(json.dumps({'status':'ordinary floating point diagnostics for claimed main terms, not proof','rows':rows},indent=2)+'\n')
for r in rows:print(r['t'],[(x['n'],round(x['abs_error_over_cuberoot_t'],4),round(x['abs_error_over_sqrt_t'],4)) for x in r['traces']])
