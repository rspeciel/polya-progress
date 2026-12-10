#!/usr/bin/env python3
"""Build matched-radius comparisons from retained evidence; never rerun solvers."""
import os
from pathlib import Path
import csv,json
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[1]
FEM=ROOT/'2026-10-14-eccentric-annuli-fem-search/computations'
BASE=ROOT/'2026-10-14-eccentric-annuli-baseline/computations'
VALID=ROOT/'2026-10-14-eccentric-annuli-validation/computations/data'

def records(path):
    return [json.loads(s) for s in path.read_text().splitlines() if s.strip()] if path.exists() else []

fem=[]
for path in sorted((FEM/'data').glob('*results.jsonl')):
    fem += records(path)
successful=[x for x in fem if 'eigenvalues' in x]
byid={x['id']:x for x in successful}
fem=list(byid.values())
rows=[]
for r in sorted(set(x['geometry']['radii'][0] for x in fem)):
    group=[x for x in fem if x['geometry']['radii'][0]==r and np.linalg.norm(x['geometry']['centers'][0])>0]
    if not group:continue
    best=min(group,key=lambda x:min(x['ratios'][:256]))
    k=int(np.argmin(best['ratios'][:256]))+1
    eta=np.linalg.norm(best['geometry']['centers'][0])/(1-r)
    path=BASE/f'spectrum_r{r:.10f}.npz'
    if not path.exists():continue
    centered=np.load(path)['modes'][:256,0]*(1-r*r)/(4*np.arange(1,257))
    kc=int(np.argmin(centered))+1
    ratio=best['ratios'][k-1]
    rows.append({'r':r,'eta':float(eta),'d':float(eta*(1-r)),'k_eccentric':k,
                 'R_eccentric':ratio,'deficit_eccentric':k*(ratio-1),
                 'k_concentric':kc,'R_concentric':float(centered[kc-1]),
                 'R_concentric_same_rank':float(centered[k-1]),
                 'gap_change_percent':100*((ratio-1)/(centered[kc-1]-1)-1),
                 'artifact':best['artifact']})
with (HERE/'matched_radius_comparison.csv').open('w') as f:
    writer=csv.DictWriter(f,fieldnames=list(rows[0]) if rows else ['r'])
    writer.writeheader();writer.writerows(rows)

core=records(HERE/'core_sweep.jsonl');opt=records(HERE/'optimization.jsonl')
high=[]
for path in sorted(VALID.glob('*results.jsonl')):
    for rec in records(path):
        if rec.get('reported_count',0)>256:
            high.append({k:rec[k] for k in ['r','eta','reported_count','reported_best_rank','reported_best_ratio','elapsed_seconds','artifact']})
summary={'fem_successful_distinct':len(fem),'core_spectral_solves':len(core),
         'optimization_spectral_solves':len(opt),'comparison_rank_cap':256,
         'matched_radius_rows':rows,'highrank':high,
         'best_fem':min(rows,key=lambda x:x['R_eccentric']) if rows else None,
         'best_core':{k:v for k,v in min(core,key=lambda x:x['best_ratio']).items() if not isinstance(v,list)} if core else None,
         'best_optimization':{k:v for k,v in min(opt,key=lambda x:x['best_ratio']).items() if not isinstance(v,list)} if opt else None}
(HERE/'summary.json').write_text(json.dumps(summary,indent=2)+'\n')

plt.rcParams.update({'font.size':10,'axes.spines.top':False,'axes.spines.right':False})
fig,axes=plt.subplots(1,2,figsize=(12,4.5),layout='constrained')
for r in [.175,.4,.7,.9]:
    group=sorted([x for x in fem if abs(x['geometry']['radii'][0]-r)<1e-10],
                  key=lambda x:np.linalg.norm(x['geometry']['centers'][0]))
    if not group:continue
    etas=[np.linalg.norm(x['geometry']['centers'][0])/(1-r) for x in group]
    gaps=[min(x['ratios'][:256])-1 for x in group]
    axes[0].plot(etas,100*np.array(gaps),'o-',ms=3,label=f'$r={r:g}$')
axes[0].set(xlabel=r'Relative displacement $\eta=d/(1-r)$',ylabel='Smallest gap above Pólya (%)',
            title='Through rank 256: sampled offsets',yscale='log')
from matplotlib.ticker import FixedLocator,ScalarFormatter,NullFormatter
axes[0].yaxis.set_major_locator(FixedLocator([5,7,10,15,20,30,40]))
axes[0].yaxis.set_major_formatter(ScalarFormatter())
axes[0].yaxis.set_minor_formatter(NullFormatter())
axes[0].legend(ncol=2,fontsize=9,loc='center',bbox_to_anchor=(.5,.65));axes[0].grid(alpha=.2)
rec=json.loads((HERE/'near_concentric_r0175_eta005.json').read_text())
exact_path=HERE/'near_concentric_r0175_eta005_refined.json'
if exact_path.exists():rec=json.loads(exact_path.read_text())
r=rec['r'];k=np.arange(1,257)
ecc=(1-r*r)*np.array(rec['eigenvalues'][:256])/(4*k)
center=(1-r*r)*np.load(BASE/f'spectrum_r{r:.10f}.npz')['modes'][:256,0]/(4*k)
if (HERE/'optimized_best_refined.json').exists():
    rec=json.loads((HERE/'optimized_best_refined.json').read_text());r=rec['r']
    ecc=(1-r*r)*np.array(rec['eigenvalues'][:256])/(4*k)
    center=(1-r*r)*np.load(BASE/'eccentric_refined_finalist_concentric.npz')['modes'][:256,0]/(4*k)
for values,label,color in [(center,'Concentric annulus','#64748b'),(ecc,f'Eccentric: $\\eta={rec["eta"]:.6f}$','#176b96')]:
    axes[1].plot(k,100*(np.minimum.accumulate(values)-1),label=label,color=color)
axes[1].set(xlabel='Rank cutoff $K$',ylabel=r'$100\,[\min_{k\leq K} R_k-1]$',title=f'Matched hole radius $r={r:.6f}$',ylim=(0,35),xlim=(30,256))
axes[1].legend(fontsize=9);axes[1].grid(alpha=.2)
fig.suptitle('Eccentric annuli: numerical gaps above the Pólya bound',fontsize=13)
fig.savefig(HERE.parent/'comparison.png',dpi=180)
fig.savefig(HERE.parent/'comparison.svg')
print(json.dumps({k:v for k,v in summary.items() if k not in ('matched_radius_rows','best_core','best_optimization')},indent=2))
