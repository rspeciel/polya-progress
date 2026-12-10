"""Run and persist one disk-room refinement. No interval certification."""
import argparse,json
from pathlib import Path
import numpy as np
from threadpoolctl import threadpool_limits
from disk_rooms import geometry,DiskRooms,scan
p=argparse.ArgumentParser();p.add_argument('--radius',type=float,default=.97);p.add_argument('--cutoff',type=float,default=26);p.add_argument('--g',type=int,default=8);p.add_argument('--nq',type=int,default=44);p.add_argument('--kind',default='kagome');p.add_argument('--angle',type=float,default=60);a=p.parse_args()
with threadpool_limits(limits=1):
 lat,cen=geometry(a.kind,a.angle);model=DiskRooms(lat,cen,a.radius,a.cutoff,a.nq)
 row,sp=scan(model,a.g,300);row.update(kind=a.kind,angle=a.angle,radius=a.radius,cutoff=a.cutoff,g=a.g,nq=a.nq,emax=300)
 stem=f'rooms_target_{a.kind}_r{a.radius:g}_j{a.cutoff:g}_g{a.g}_q{a.nq}'
 Path(stem+'.json').write_text(json.dumps(row,indent=2));ll=np.array([len(e) for e in sp]);ss=np.full((len(sp),ll.max()),np.nan)
 for i,e in enumerate(sp):ss[i,:len(e)]=e
 np.savez_compressed(stem+'.npz',spectra=ss,lengths=ll,lattice=lat,centers=cen,roots=model.roots,orders=model.orders)
 print(json.dumps(row),flush=True)
