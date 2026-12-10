"""Exploratory boundary-pressure gradients for a coherent six-disk obstacle.
The underlying formula is derived in the accompanying note. No shape-stepping
or noncircular scattering calculation is performed by this script.
"""
import json
from pathlib import Path
import numpy as np
from scipy.linalg import solve
from scipy.special import hankel1
from threadpoolctl import threadpool_limits
from scattering import interaction_matrix,determinant_at
rows=[];alpha=2*np.pi*np.arange(6)/6;centers=2.05*np.c_[np.cos(alpha),np.sin(alpha)];radii=np.ones(6)
nang=256;angles=2*np.pi*np.arange(nang)/nang;dirs=np.c_[np.cos(angles),np.sin(angles)]
with threadpool_limits(limits=1):
 for s in [1.,3.,5.,8.]:
  matrix,m,jj,hh=interaction_matrix(s,centers,radii,24);rhs=[]
  for c,j in zip(centers,jj):
   inc=np.exp(1j*s*(c@dirs.T))[None,:]*(1j)**m[:,None]*np.exp(-1j*m[:,None]*angles[None,:])
   rhs.append(-j[:,None]*inc)
  b=solve(matrix,np.vstack(rhs));pressure=[]
  for i in range(6):
   coeff=2j/np.pi*b[i*len(m):(i+1)*len(m)]/(jj[i]*hh[i])[:,None]
   dn=np.exp(1j*angles[:,None]*m[None,:])@coeff
   pressure.append(np.mean(abs(dn)**2,axis=1)/(4*np.pi))
  pressure=np.array(pressure);bulk=s*s/(4*np.pi)
  derivative_radial=float(2*np.pi*np.sum(np.mean(pressure,axis=1)))
  ellipse_gain=float(-2*np.pi*np.sum(np.mean(pressure*np.cos(2*(angles[None,:]-alpha[:,None])),axis=1)))
  fd=[]
  independent_deriv=6*2/(np.pi**2)*np.sum(1/abs(hankel1(m,s))**2)
  for h in [1e-4,1e-5]:
   lo,_=determinant_at(s,centers,radii-h,24);hi,_=determinant_at(s,centers,radii+h,24)
   value=float(independent_deriv+np.angle(np.exp(1j*(hi-lo)))/(2*h*np.pi))
   fd.append(dict(step=h,derivative=value,discrepancy=value-derivative_radial))
  row=dict(frequency=s,order=24,incident_angles=nang,boundary_angles=nang,pressure_min=float(pressure.min()),pressure_max=float(pressure.max()),
   bulk=bulk,uniform_radius_phase_derivative=derivative_radial,area_preserving_radial_ellipse_deficit_derivative=ellipse_gain,finite_difference_checks=fd)
  rows.append(row);Path('scattering_shape_gradient.json').write_text(json.dumps(rows,indent=2))
  np.savez_compressed(f'pressure_ring6_s{s:g}.npz',angles=angles,centers=centers,pressure=pressure,deficit_gradient=bulk-pressure)
  print(json.dumps(row),flush=True)
