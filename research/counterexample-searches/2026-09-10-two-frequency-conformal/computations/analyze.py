"""Recompute report quantities from every complete saved finite spectrum."""
import argparse
from fractions import Fraction
import json
from pathlib import Path
import numpy as np
from run_campaign import specifications
from solver import disk_spectrum


def analyze(data):
    rows=[];spectra={}
    for spec in specifications():
        name=spec['name'];row=json.loads((data/(name+'.json')).read_text())
        with np.load(data/(name+'.npz')) as archive:
            vals=archive['eigenvalues'];ratios=archive['ratios']
        alpha=Fraction(1)+Fraction(spec['a'])**2/(spec['m']+1)+Fraction(spec['b'])**2/(spec['m']+2)
        assert row['alpha']==str(alpha)
        assert row['dimension']==(spec['P']+1)*(spec['P']+2)//2==len(vals)
        assert np.all(np.isfinite(vals)) and np.all(vals>0) and np.all(np.diff(vals)>=0)
        expected=float(alpha)*vals[:spec['kmax']]/(4*np.arange(1,spec['kmax']+1))
        assert np.array_equal(expected,ratios)
        assert row['target_count']==np.count_nonzero(vals<4*spec['target']/float(alpha))
        assert row['best_rank']==np.argmin(ratios)+1
        assert abs(row['best_ratio']-ratios.min())<1e-14
        row['name']=name;rows.append(row);spectra[name]=vals
    refinements=[]
    for m,Ps,kmax in [(12,[80,100,120],800),(24,[140,160,180],3000)]:
        for low,high in zip(Ps[:-1],Ps[1:]):
            x=spectra[f'two_m{m}_P{low}'][:kmax];y=spectra[f'two_m{m}_P{high}'][:kmax]
            delta=(x-y)/x
            assert delta.min()>-1e-9
            alpha=next(float(Fraction(r['alpha'])) for r in rows if r['name']==f'two_m{m}_P{low}')
            ratio_drop=alpha*(x-y)/(4*np.arange(1,kmax+1))
            refinements.append({'m':m,'from_P':low,'to_P':high,'kmax':kmax,
                'max_relative_ritz_decrease':float(delta.max()),
                'largest_relative_upward_roundoff':float(max(0,-delta.min())),
                'max_normalized_ratio_decrease':float(ratio_drop.max()),
                'improvement_over_previous_minimum_margin':float(ratio_drop.max()/(
                    min(r['best_ratio'] for r in rows if r['name']==f'two_m{m}_P{low}')-1))})
    x=spectra['two_m24_P140'][:3000];y=spectra['two_m24_P140_Q280'][:3000]
    quad={'from_Q':174,'to_Q':280,'max_relative_spectral_change_first3000':float(np.max(abs(x-y)/x))}
    assert quad['max_relative_spectral_change_first3000']<1e-8
    disk=disk_spectrum(3100)
    controls=[]
    for name,kmax,target in [('disk_m12_P80',800,625),('disk_m24_P140',3000,2500)]:
        vals=spectra[name][:kmax]
        controls.append({'name':name,'kmax':kmax,
            'max_relative_ritz_excess_over_bessel':float(np.max((vals-disk[:kmax])/disk[:kmax])),
            'min_relative_ritz_excess_over_bessel':float(np.min((vals-disk[:kmax])/disk[:kmax])),
            'bessel_count_at_4target':int(np.count_nonzero(disk<4*target)),
            'ritz_count_at_4target':int(np.count_nonzero(spectra[name]<4*target))})
        assert controls[-1]['bessel_count_at_4target']==controls[-1]['ritz_count_at_4target']
    historical={'name':'single50_m24_P140','previous_record_count':2447,
        'new_count':next(r['target_count'] for r in rows if r['name']=='single50_m24_P140')}
    assert historical['new_count']==historical['previous_record_count']
    screens=[]
    for m,k in [(12,625),(24,2500),(72,22500)]:
        a=b=.45;A=a/(m+1);B=b/(m+2);s=np.hypot(A,B);h=A*B/s
        alpha=1+a*a/(m+1)+b*b/(m+2);R2=(1+s)*(1+s+h*h)
        nu=disk[k-1] if k<=len(disk) else disk_spectrum(k)[-1]
        screens.append({'m':m,'rank':k,'origin_radius_squared':(1+A+B)**2,
            'explicit_offcenter_radius_squared':float(R2),'center':float(h),
            'numerical_disk_eigenvalue':float(nu),
            'numerical_origin_lower_ratio':float(alpha*nu/(4*k*(1+A+B)**2)),
            'numerical_offcenter_lower_ratio':float(alpha*nu/(4*k*R2)),
            'status':'diagnostic evaluation of rigorous formula; Bessel values not certified'})
    return {'completed_runs':len(rows),'assessed_ranks':{'m12':[1,800],'m24':[1,3000]},
        'total_saved_ritz_values':sum(r['dimension'] for r in rows),
        'all_tested_ratios_above_one':all(r['best_ratio']>1 for r in rows),
        'runs':rows,'nested_refinements':refinements,'quadrature':quad,
        'disk_controls':controls,'historical_control':historical,'geometric_screens':screens},disk


if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--data',type=Path,default=Path(__file__).parent/'data')
    p.add_argument('--output-dir',type=Path,default=Path(__file__).parent/'replay_checks')
    args=p.parse_args();r,disk=analyze(args.data);args.output_dir.mkdir(parents=True,exist_ok=True)
    (args.output_dir/'analysis.json').write_text(json.dumps(r,indent=2)+'\n')
    np.savez_compressed(args.output_dir/'bessel_control.npz',disk_eigenvalues=disk)
    print(json.dumps({k:v for k,v in r.items() if k!='runs'},indent=2))
