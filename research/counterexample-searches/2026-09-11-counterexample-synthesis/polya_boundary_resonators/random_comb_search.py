import os
os.environ.setdefault('OPENBLAS_NUM_THREADS','1')
os.environ.setdefault('OMP_NUM_THREADS','1')
import numpy as np,json,time,argparse
from comb_dtn import Port,scan

p=argparse.ArgumentParser();p.add_argument('--start',type=int,default=0);p.add_argument('--stop',type=int,default=100)
p.add_argument('--output',default='random_comb.json');args=p.parse_args()
rng=np.random.default_rng(19460909)
geoms=[]
for i in range(100):
    H=np.exp(rng.uniform(np.log(.06),np.log(2.5)))
    a1,a2=rng.uniform(.2,.98,2)
    b1,b2=np.exp(rng.uniform(np.log(.08),np.log(1.6),2))
    shift=rng.uniform(0,.5)
    geoms.append((float(H),[Port(.5,float(a1),float(b1),1),Port(float(shift),float(a2),float(b2),0)]))
for i in range(30):
    H=np.exp(rng.uniform(np.log(.06),np.log(1.5)))
    aa=rng.uniform(.1,.49,4);bb=np.exp(rng.uniform(np.log(.08),np.log(1.5),4))
    geoms.append((float(H),[Port(c,float(a),float(b),side) for c,a,b,side in zip([.25,.75,.25,.75],aa,bb,[1,1,0,0])]))
allruns=[]
if os.path.exists(args.output):allruns=json.load(open(args.output))['runs']
t0=time.time()
for i in range(args.start,min(args.stop,len(geoms))):
    if any(r['index']==i for r in allruns):continue
    H,ps=geoms[i]
    Es=np.linspace(5.037,600.037,200)
    r=scan(H,ps,Es,J=5,N=96,g=24)
    r['index']=i
    rows=np.array(r['rows']);E=rows[:,0]
    lip=rows[:,3]*E/(np.sqrt(E)+np.pi/r['g'])**2
    ix=int(np.argmax(lip));r['best_lipschitz_adjusted_ratio']=float(lip[ix]);r['best_lipschitz_row']=r['rows'][ix]
    allruns.append(r)
    with open(args.output,'w') as f:json.dump({'runs':allruns,'batch_seconds':time.time()-t0},f)
    print(i,'best raw',rows[:,3].max(),'best lip',lip[ix],'E',E[ix],'H',H,'ports',ps,'seconds',time.time()-t0,flush=True)
