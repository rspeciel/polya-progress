import numpy as np
from bergman_union import union
rng=np.random.default_rng(1)
worst=(9,None)
for trial in range(3000):
    m=rng.integers(2,7)
    radii=[1.0]+list(np.exp(rng.uniform(np.log(0.03),0,m-1)))
    # optional multiplicities
    mult=rng.integers(1,30,size=m-1)
    rad=[1.0]+[r for r,c in zip(radii[1:],mult) for _ in range(c)]
    res=union(rad,800)
    mm=min(res,key=lambda x:x[1])
    if mm[1]<worst[0]:
        worst=(mm[1],(radii,list(mult),mm)); print(worst,flush=True)
