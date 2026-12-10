import os
os.environ.setdefault('OPENBLAS_NUM_THREADS','1')
os.environ.setdefault('OMP_NUM_THREADS','1')
import numpy as np,json,time,argparse
from brick_network import Brick,scan
p=argparse.ArgumentParser();p.add_argument('--index',type=int,default=5);p.add_argument('--J',type=int,default=8);p.add_argument('--g',type=int,default=25);p.add_argument('--N',type=int,default=1024);p.add_argument('--lo',type=float,default=140.017);p.add_argument('--hi',type=float,default=175.017);p.add_argument('--count',type=int,default=100);p.add_argument('--output',default='brick_refine.json');p.add_argument('--near-free',action='store_true');args=p.parse_args()
if args.near_free:gm=Brick(1.9,1.8,2.,1.75,.87)
else:
    old=json.load(open('bricks.json'))['runs'];gm=Brick(**next(r for r in old if r['index']==args.index)['geometry'])
t0=time.time();r=scan(gm,np.linspace(args.lo,args.hi,args.count),J=args.J,N=args.N,g=args.g)
r['source_index']=args.index if not args.near_free else None;r['elapsed_seconds']=time.time()-t0
r['best_raw']=max(r['rows'],key=lambda x:x[3]);r['best_lipschitz']=max(r['rows'],key=lambda x:x[4])
with open(args.output,'w') as f:json.dump(r,f)
print('geometry',gm,'area',gm.area,'elapsed',r['elapsed_seconds'],'best raw',r['best_raw'],'best lip',r['best_lipschitz'],'tail',r['parallel_tail']+r['adjacent_tail'],flush=True)
