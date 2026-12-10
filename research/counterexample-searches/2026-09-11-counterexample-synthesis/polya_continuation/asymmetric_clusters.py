"""Fixed-area alternating-radius six-disk clusters; full coherent determinant."""
import json
from pathlib import Path
import numpy as np
from scipy.special import hankel1
from threadpoolctl import threadpool_limits
from scattering_clusters import vertical_phase

def single_loss(x,m=32):
 ss=np.unique(np.r_[np.geomspace(.005,min(.2,x),50),np.linspace(min(.2,x),x,max(2,int(x/.015)+1))])
 aa=np.unwrap(np.angle(hankel1(np.arange(m+1)[None,:],ss[:,None])),axis=0)+np.pi/2
 return float((aa[-1,0]+2*np.sum(aa[-1,1:]))/np.pi)
def main():
 rows=json.loads(Path('asymmetric_clusters.json').read_text()) if Path('asymmetric_clusters.json').exists() else [];ang=2*np.pi*np.arange(6)/6;centers=2.05*np.c_[np.cos(ang),np.sin(ang)]
 with threadpool_limits(limits=1):
  for a in [1.05,1.2,1.35,1.4]:
   b=np.sqrt(2-a*a);radii=np.array([a,b,a,b,a,b])
   for s in [1.,3.,5.,8.]:
    if any(row['large_radius']==a and row['frequency']==s for row in rows):continue
    interaction,jump=vertical_phase(s,centers,radii,24,120)
    if jump>1.3:interaction,jump=vertical_phase(s,centers,radii,24,240)
    independent=3*(single_loss(s*a)+single_loss(s*b));budget=1.5*s*s
    row=dict(large_radius=a,small_radius=float(b),frequency=s,order=24,interaction=interaction,independent_phase=independent,
     area_over_pi=6.,phase=independent+interaction,budget=budget,deficit=independent+interaction-budget,
     ratio=(independent+interaction)/budget,max_vertical_step=jump)
    rows.append(row);Path('asymmetric_clusters.json').write_text(json.dumps(rows,indent=2));print(json.dumps(row),flush=True)

if __name__=='__main__':main()
