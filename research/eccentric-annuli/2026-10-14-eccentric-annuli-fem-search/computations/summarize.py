#!/usr/bin/env python3
"""Build tables directly from retained FEM and separated concentric arrays."""
import csv,json
from pathlib import Path
import numpy as np
HERE=Path(__file__).resolve().parent
BASE=HERE.parent.parent/'2026-10-14-eccentric-annuli-baseline/computations'

def main():
    results=[json.loads(line) for p in sorted((HERE/'data').glob('*results.jsonl')) for line in p.read_text().splitlines()]
    errors=[v for v in results if 'error' in v];good=[v for v in results if 'error' not in v]
    rows=[];byradius={}
    sp=BASE/'disk_screen.json'
    screens=json.loads(sp.read_text()) if sp.exists() else []
    for v in good:
        g=v['geometry'];r=g['r'];eta=g['eta'];vals=np.asarray(v['eigenvalues']);ratios=np.asarray(v['ratios']);n=v['report_count'];ratios=ratios[:n]
        i=int(np.argmin(ratios));row=dict(id=v['id'],r=r,eta=eta,d=eta*(1-r),gap=(1-r)*(1-eta),requested=v['requested_count'],reported=n,best_rank=i+1,best_ratio=float(ratios[i]),closest_percent_above_polya=float(100*(ratios[i]-1)),max_relative_residual=v['max_relative_residual'],mass_gram_error=v['mass_gram_error'],area_loss_fraction=v['area_loss_fraction'],free_dofs=v['free_dofs'],elapsed_seconds=v['elapsed_seconds'],artifact=v['artifact'])
        for cutoff in [16,32,64,128,256]:
            key=f'best_through_{cutoff}'
            if key in v:row[f'best_through_{cutoff}_rank']=v[key]['rank'];row[f'best_through_{cutoff}_ratio']=v[key]['ratio']
        path=BASE/f'spectrum_r{r:.10f}.npz'
        if path.exists():
            b=np.load(path);lam=b['modes'][:n,0];br=(1-r*r)*lam/(4*np.arange(1,n+1));j=int(np.argmin(br));dif=ratios/br-1;k=int(np.argmin(dif))
            row.update(concentric_best_rank=j+1,concentric_best_ratio=float(br[j]),difference_from_concentric_minimum=float(ratios[i]-br[j]),gap_relative_to_concentric_minimum=float((ratios[i]-1)/(br[j]-1)),concentric_ratio_at_best_rank=float(br[i]),gap_relative_to_concentric_same_rank=float((ratios[i]-1)/(br[i]-1)),most_reduced_eigenvalue_rank=k+1,most_reduced_eigenvalue_fraction=float(dif[k]),ranks_below_concentric=int(sum(dif < -1e-6)))
        screen=next((v for v in screens if abs(v['r']-r)<1e-8),None)
        if screen is not None:
            unresolved=np.array([k-1 for k in screen['remaining_ranks'] if k<=n],dtype=int)
            row['unscreened_rank_count']=len(unresolved)
            if len(unresolved):
                k=int(unresolved[np.argmin(ratios[unresolved])]);row.update(best_unscreened_rank=k+1,best_unscreened_ratio=float(ratios[k]))
        rows.append(row);byradius.setdefault(r,[]).append(row)
    per_radius=[]
    for r,group in sorted(byradius.items()):
        ecc=[v for v in group if v['eta']>0]
        per_radius.append(dict(r=r,completed=len(group),best_any=min(group,key=lambda v:v['best_ratio']),best_eccentric=min(ecc,key=lambda v:v['best_ratio']) if ecc else None))
    tail_best=min(good,key=lambda v:min(v['ratios'])) if good else None
    all_retained_best=None if tail_best is None else dict(id=tail_best['id'],rank=int(np.argmin(tail_best['ratios']))+1,ratio=float(min(tail_best['ratios'])))
    summary=dict(analytically_excluded_case_count=6,analytic_exclusion_radius=.999,analytic_exclusion_rank_cap=1024,all_retained_best=all_retained_best,status='floating conforming Ritz diagnostics; no complete-spectrum or continuum exclusion certificate',completed=len(good),errors=errors,total_retained_eigenvalues=sum(v['requested_count'] for v in good),total_reported_ranks=sum(v['report_count'] for v in good),best_any=min(rows,key=lambda v:v['best_ratio']) if rows else None,best_eccentric=min([v for v in rows if v['eta']>0],key=lambda v:v['best_ratio']) if any(v['eta']>0 for v in rows) else None,best_above_small_hole_cutoff=min([v for v in rows if v['r']>.1437762132 and v['eta']>0],key=lambda v:v['best_ratio']) if any(v['r']>.1437762132 and v['eta']>0 for v in rows) else None,per_radius=per_radius,rows=rows)
    (HERE/'summary.json').write_text(json.dumps(summary,indent=2)+'\n')
    if rows:
        keys=list(dict.fromkeys(k for row in rows for k in row))
        with (HERE/'spectral_summary.csv').open('w',newline='') as f:
            writer=csv.DictWriter(f,keys);writer.writeheader();writer.writerows(rows)
    print(json.dumps({k:v for k,v in summary.items() if k not in ['rows','per_radius']},indent=2))
    for line in per_radius:
        v=line['best_eccentric'] or line['best_any'];print(f"r={line['r']:.3f}, n={line['completed']:2d}, eta={v['eta']:.4f}, k={v['best_rank']:3d}, R={v['best_ratio']:.8f}, annulus={v.get('concentric_best_ratio')}, gap relative={v.get('gap_relative_to_concentric_minimum')}")
if __name__=='__main__':main()
