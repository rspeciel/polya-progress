"""Angular-order and vertical-path diagnostics at selected frequencies."""
import json
from pathlib import Path
import numpy as np
from threadpoolctl import threadpool_limits
from scattering_rings import Ring
from scattering_clusters import vertical_phase
rows=[]
with threadpool_limits(limits=1):
 for n in [6,8]:
  coarse=Ring(n,.05,24);fine=Ring(n,.05,36)
  for s in [.5,1.,3.,5.,8.]:
   a,j=coarse.vertical(s,80);b,k=fine.vertical(s,160)
   row=dict(n=n,gap=.05,frequency=s,coarse_order=24,fine_order=36,coarse_steps=80,fine_steps=160,
    coarse_interaction=a,fine_interaction=b,discrepancy=b-a,coarse_max_step=j,fine_max_step=k)
   rows.append(row);Path('scattering_refinement.json').write_text(json.dumps(rows,indent=2));print(json.dumps(row),flush=True)
