"""Independent elementary area and phase-grid accounting checks."""
import json
from pathlib import Path
import numpy as np
from disk_rooms import geometry

def kagome_area(r):
 if r<=1/np.sqrt(3):
  lens=2*r*r*np.arccos(1/(2*r))-.5*np.sqrt(4*r*r-1)
  return 3*np.pi*r*r-6*lens
 return np.sqrt(3)/2-np.pi*r*r+3*np.sqrt(r*r-.25)+6*r*r*np.arcsin(1/(2*r))

def free_count(lattice,g,energy):
 rec=2*np.pi*np.linalg.inv(lattice).T
 n=np.array([(i,j) for i in range(-15,16) for j in range(-15,16)])
 result=[]
 for i in range(g):
  for j in range(g):
   theta=np.array([i+.5,j+.5])/g-.5
   k=(n+theta)@rec.T
   result.append(np.count_nonzero(np.sum(k*k,axis=1)<=energy))
 return np.mean(result)
rows=[]
for name in ['rooms_initial.json','rooms_kagome.json','rooms_kagome_additional.json','rooms_refined.json']:
 for r in json.loads(Path(name).read_text()):
  lat,_=geometry(r['kind'],r.get('angle',60.));full=abs(np.linalg.det(lat));en=r['energy'];nf=free_count(lat,r['g'],en)
  row=dict(source=name,kind=r['kind'],radius=r['radius'],g=r['g'],energy=en,
    free_sampled_count=float(nf),free_quadrature_error=float(nf-full*en/(4*np.pi)),
    free_to_trial_count_loss=float(nf-r['mean_count']),removed_area_budget=float((full-r['area'])*en/(4*np.pi)),
    surplus=r['surplus'])
  if r['kind']=='kagome':row['closed_area_discrepancy']=float(kagome_area(r['radius'])-r['area'])
  rows.append(row)
Path('area_and_free_count_checks.json').write_text(json.dumps(rows,indent=2))
for r in rows:
 if r['radius']>.69 and (r['kind']=='rhombic' or r['radius']>.96):print(json.dumps(r))
print('Maximum closed-area discrepancy:',max(abs(r.get('closed_area_discrepancy',0)) for r in rows))
