import json
from pathlib import Path
import numpy as np
from threadpoolctl import threadpool_limits
from disk_rooms import geometry,DiskRooms,scan
rows=[]
with threadpool_limits(limits=1):
    for radius in [.52,.56,.62,.72,.82,.92,.97]:
        lattice,centers=geometry('kagome')
        model=DiskRooms(lattice,centers,radius,20,32)
        row,spec=scan(model,8,300)
        row.update(kind='kagome',radius=radius,cutoff=20,nq=32,g=8,emax=300)
        rows.append(row)
        print(json.dumps(row),flush=True)
        Path('rooms_kagome.json').write_text(json.dumps(rows,indent=2))
        ll=np.array([len(e) for e in spec]); a=np.full((len(spec),ll.max()),np.nan)
        for i,e in enumerate(spec):a[i,:len(e)]=e
        np.savez_compressed(f'rooms_kagome_r{radius}.npz',spectra=a,lengths=ll,roots=model.roots,orders=model.orders)
