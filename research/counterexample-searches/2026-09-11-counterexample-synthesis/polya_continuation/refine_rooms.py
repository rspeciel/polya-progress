import json,time
from pathlib import Path
import numpy as np
from threadpoolctl import threadpool_limits
from disk_rooms import geometry,DiskRooms,scan,overlap,disk_modes
rows=[]
with threadpool_limits(limits=1):
 for kind,angle,radius,cutoff,g,nq in [
  ('rhombic',90.,.6967514421272201,26.,16,44),
  ('kagome',60.,.97,26.,16,44),
  ('kagome',60.,.82,26.,12,44)]:
  a,c=geometry(kind,angle);model=DiskRooms(a,c,radius,cutoff,nq)
  row,sp=scan(model,g,300);row.update(kind=kind,angle=angle,radius=radius,cutoff=cutoff,g=g,nq=nq,emax=300)
  rows.append(row);Path('rooms_refined.json').write_text(json.dumps(rows,indent=2))
  ll=np.array([len(e) for e in sp]);ss=np.full((len(sp),ll.max()),np.nan)
  for i,e in enumerate(sp):ss[i,:len(e)]=e
  np.savez_compressed(f'rooms_refined_{kind}_r{radius:.8f}.npz',spectra=ss,lengths=ll,roots=model.roots,orders=model.orders)
  print(json.dumps(row),flush=True)
 # Two different Gaussian quadrature orders for every distinct nearest-neighbor distance.
 checks=[]
 for radius,distance in [(.5580127,1.),(.6967514421272201,1.),(.82,1.),(.97,1.),(.97,np.sqrt(3))]:
  z,m=disk_modes(20)
  m1,k1=overlap(radius,distance,z,m,32);m2,k2=overlap(radius,distance,z,m,52)
  checks.append(dict(radius=radius,distance=distance,max_mass_discrepancy=float(np.max(abs(m1-m2))),
                     max_stiffness_discrepancy=float(np.max(abs(k1-k2)))))
 Path('rooms_quadrature_checks.json').write_text(json.dumps(checks,indent=2));print(json.dumps(checks),flush=True)
