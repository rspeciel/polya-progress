"""Compare quadrature orders for selected complete lens matrices."""
import json,time
from pathlib import Path
import numpy as np
from threadpoolctl import threadpool_limits
from disk_rooms import overlap,disk_modes
rows=[];roots,orders=disk_modes(20)
with threadpool_limits(limits=1):
 for radius,distance in [(.6967514421272201,1.),(.97,1.),(.97,np.sqrt(3))]:
  t=time.monotonic();m1,k1=overlap(radius,distance,roots,orders,32)
  print('coarse complete',radius,distance,flush=True)
  m2,k2=overlap(radius,distance,roots,orders,44)
  row=dict(radius=radius,distance=distance,dimension=len(roots),coarse_nq=32,fine_nq=44,
   max_mass_discrepancy=float(np.max(abs(m2-m1))),max_stiffness_discrepancy=float(np.max(abs(k2-k1))),elapsed_seconds=time.monotonic()-t)
  rows.append(row);Path('rooms_quadrature_checks.json').write_text(json.dumps(rows,indent=2));print(json.dumps(row),flush=True)
