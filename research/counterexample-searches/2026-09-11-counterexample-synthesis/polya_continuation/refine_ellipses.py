"""Resolve the locally favorable ellipse direction and check discretization."""
import json
from pathlib import Path
import numpy as np
from threadpoolctl import threadpool_limits
from ellipse_clusters import EllipseRing
from asymmetric_clusters import single_loss
rows=json.loads(Path('ellipse_refinement.json').read_text()) if Path('ellipse_refinement.json').exists() else [];s=8.;disk=single_loss(s,36)
with threadpool_limits(limits=1):
 for nodes,ts in [(64,[.001,.005,.01,.02,.03,.04]),(96,[0.,.001,.01,.03,.05,.5])]:
  base=EllipseRing(0,nodes).isolated_phase(s)[0]
  for t in ts:
   if any(r['nodes']==nodes and r['t']==t for r in rows):continue
   model=EllipseRing(t,nodes);arg,unit,res=model.isolated_phase(s,check=True)
   if t<.1:iso=disk-np.angle(np.exp(1j*(arg-base)))/(2*np.pi)
   else:
    aa=[EllipseRing(tt,nodes).isolated_phase(s)[0] for tt in np.linspace(0,t,31)]
    iso=disk-(np.unwrap(aa)[-1]-aa[0])/(2*np.pi)
   inter,jump=model.interaction(s,140)
   row=dict(t=t,frequency=s,nodes=nodes,vertical_steps=140,isolated_loss=float(iso),interaction=inter,
    phase=float(6*iso+inter),deficit=float(6*iso+inter-96),ratio=float((6*iso+inter)/96),
    max_vertical_step=jump,isolated_unitarity_error=unit,isolated_boundary_residual=res)
   rows.append(row);Path('ellipse_refinement.json').write_text(json.dumps(rows,indent=2));print(json.dumps(row),flush=True)
