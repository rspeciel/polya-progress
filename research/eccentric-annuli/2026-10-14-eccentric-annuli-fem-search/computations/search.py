#!/usr/bin/env python3
"""Eccentric circular-annulus FEM scan; floating diagnostics only."""
import argparse, hashlib, importlib.util, json, os, platform, time
from pathlib import Path
import numpy as np

HERE=Path(__file__).resolve().parent
SOURCE=HERE.parent.parent.parent/'circular-holes/2026-10-14-high-perimeter-circular-search/computations/circular_fem.py'
spec=importlib.util.spec_from_file_location('circular_fem',SOURCE)
fem=importlib.util.module_from_spec(spec);spec.loader.exec_module(fem)

def candidates():
    cases=[];seen=set()
    def add(r,eta,group):
        key=(r,eta)
        if key in seen:return
        seen.add(key)
        cases.append(dict(id=f'r{r:g}_eta{eta:g}',centers=[[eta*(1-r),0.]],radii=[r],r=r,eta=eta,group=group))
    for r in [.145,.2,.35,.5,.7,.9]:
        for eta in [.25,.5,.75,.95]:add(r,eta,'priority')
    for r in [.05,.1,.145,.175,.2,.25,.3,.35,.4,.45,.5,.55,.6,.65,.7,.75,.8,.85,.9,.925,.95,.975,.99]:
        for eta in [0.,.05,.15,.3,.45,.6,.75,.85,.93,.97,.99]:add(r,eta,'grid')
    for r in [.145,.35,.5,.7,.9,.975]:
        for eta in [.999,.9999]:add(r,eta,'near_contact')
    for r in [.995,.999]:
        for eta in [0.,.3,.6,.85,.95,.99]:add(r,eta,'thin')
    return cases

def main():
    p=argparse.ArgumentParser(description="Execute the fixed FEM grid, replacing r=.999 cases by the recorded uniform ray-Poincare exclusion through rank1024.");p.add_argument('--output');p.add_argument('--limit',type=int);p.add_argument('--area',type=float,default=.0008)
    p.add_argument('--shard',type=int,default=0);p.add_argument('--shards',type=int,default=1);p.add_argument('--count',type=int,default=320);p.add_argument('--report',type=int,default=256);p.add_argument('--start',type=int,default=0)
    a=p.parse_args();out=Path(a.output).resolve() if a.output else HERE/'data';out.mkdir(parents=True,exist_ok=True)
    metadata=out if a.output else HERE
    cases=candidates();(metadata/'candidates.json').write_text(json.dumps(cases,indent=2)+'\n')
    excluded=dict(status='proved uniform ray-Poincare lower bound',radius=.999,rank_cap=1024,lower_bound_using_pi_greater_than_3=dict(numerator=17973009,denominator=16400384),cases=[c for c in cases if c['r']==.999])
    assert excluded['lower_bound_using_pi_greater_than_3']['numerator']>excluded['lower_bound_using_pi_greater_than_3']['denominator']
    (metadata/'analytically_excluded.json').write_text(json.dumps(excluded,indent=2)+'\n')
    (metadata/f'environment_shard{a.shard}.json').write_text(json.dumps(dict(python=platform.python_version(),numpy=np.__version__,scipy=fem.scipy.__version__,skfem=fem.skfem.__version__,triangle=fem.triangle.__version__,source=str(SOURCE),source_sha256=hashlib.sha256(SOURCE.read_bytes()).hexdigest(),arguments=vars(a),thread_environment={k:os.environ.get(k) for k in ['OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','VECLIB_MAXIMUM_THREADS']}),indent=2)+'\n')
    receipt=out/f'search_shard{a.shard}_results.jsonl';done=set()
    for old in out.glob('*results.jsonl'):
        done.update(json.loads(s)['id'] for s in old.read_text().splitlines())
    stop=len(cases) if a.limit is None else a.start+a.limit
    for index,c in enumerate(cases[a.start:stop],a.start):
        if c['id'] in done or index%a.shards != a.shard or c['r']==.999:continue
        try:
            res=fem.solve(c,out,f'search_{index:04d}_{c["id"]}',count=a.count,max_area=a.area*(1-c['r']**2))
            ratios=np.asarray(res['ratios'])[:a.report];i=int(np.argmin(ratios));res.update(report_count=len(ratios),report_best_rank=i+1,report_best_ratio=float(ratios[i]),report_best_eigenvalue=res['eigenvalues'][i])
            for cutoff in [16,32,64,128,256]:
                if cutoff<=len(ratios):
                    j=int(np.argmin(ratios[:cutoff]));res[f'best_through_{cutoff}']=dict(rank=j+1,ratio=float(ratios[j]))
            short={k:res[k] for k in ['id','report_best_rank','report_best_ratio','elapsed_seconds','free_dofs','area_loss_fraction']}
        except Exception as e:res=dict(id=c['id'],geometry=c,error=repr(e));short=res
        with receipt.open('a') as f:f.write(json.dumps(res,default=lambda x:x.item())+'\n')
        print(json.dumps(dict(index=index,total=len(cases),**short)),flush=True)
if __name__=='__main__':main()
