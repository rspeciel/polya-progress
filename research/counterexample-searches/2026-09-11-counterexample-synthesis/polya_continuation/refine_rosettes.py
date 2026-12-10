"""Disk control, nested conformal refinement, and nonuniform two-atom tests."""
import json
from pathlib import Path
import numpy as np
from scipy.special import jn_zeros
from threadpoolctl import threadpool_limits
from conformal_rosettes import DiskPolynomialSpace
rows=[]
with threadpool_limits(limits=1):
 for p,nr,sym,atoms,tag in [(40,90,12,[(0.,1.,0.)],'disk_control'),(60,140,12,[(.25,1.,0.)],'single_atom_refined')]:
  space=DiskPolynomialSpace(p,nr);row,ev=space.mass_spectrum(sym,atoms,250);row['tag']=tag
  if tag=='disk_control':
   exact=[]
   for m in range(40):
    for z in jn_zeros(m,40):exact.extend([z*z]*(1 if m==0 else 2))
   exact=np.sort(exact)[:250]
   row['first_eigenvalue_exact']=float(exact[0]);row['first_eigenvalue_ritz']=float(ev[0])
   row['max_relative_ritz_gap_first_250']=float(np.max(ev/exact-1))
   row['min_relative_ritz_gap_first_250']=float(np.min(ev/exact-1))
  rows.append(row);Path('rosettes_followup.json').write_text(json.dumps(rows,indent=2));np.savez_compressed('rosettes_'+tag+'.npz',eigenvalues=ev)
  print(json.dumps(row),flush=True)
 space=DiskPolynomialSpace(40,100)
 for sym in [4,6,10,12]:
  for a,w,phi in [(.75,.3,2*np.pi/3),(.95,.25,5*np.pi/6),(.95,.5,np.pi/2)]:
   atoms=[(a,w,0.),(a,1-w,phi)]
   row,ev=space.mass_spectrum(sym,atoms,250);row['tag']='two_atom'
   rows.append(row);Path('rosettes_followup.json').write_text(json.dumps(rows,indent=2))
   np.savez_compressed(f'rosettes_twoatom_m{sym}_a{a}_w{w}_phi{phi:.6f}.npz',eigenvalues=ev)
   print(json.dumps(row),flush=True)
