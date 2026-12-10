#!/usr/bin/env python3
"""Verify the complete adaptive run's saved data and exact circle constraints."""
import json
from fractions import Fraction
from pathlib import Path
import numpy as np


def main():
    here=Path(__file__).resolve().parent
    settings=json.loads((here/'adaptive_settings.json').read_text())
    rows=[json.loads(line)for line in (here/'adaptive_results.jsonl').read_text().splitlines()]
    assert len(rows)==3*settings['successes_per_family']
    minimum_ratio=float('inf'); maximum_residual=0;maximum_gram=0
    per_family={}
    for row in rows:
        g=row['geometry'];rr=[Fraction(str(r))for r in g['radii']]
        cc=[[Fraction(str(v))for v in c]for c in g['centers']]
        gap=Fraction(1,1000)
        assert sum(rr)>=Fraction(str(row['perimeter_floor']))
        for c,r in zip(cc,rr):assert sum(x*x for x in c)<=(1-r-gap)**2
        for i in range(len(rr)):
            for j in range(i):
                assert sum((x-y)**2for x,y in zip(cc[i],cc[j]))>=(rr[i]+rr[j]+gap)**2
        artifact=np.load(row['artifact'])
        vals=artifact['eigenvalues'];ratios=artifact['ratios']
        assert len(vals)==160 and np.all(vals[1:]>=vals[:-1]) and vals[0]>0
        assert np.array_equal(vals,np.asarray(row['eigenvalues']))
        assert np.array_equal(ratios,np.asarray(row['ratios']))
        assert np.max(np.abs(ratios-row['area_fraction']*vals/(4*np.arange(1,161))))<1e-12
        assert len(artifact['relative_residuals'])==160
        rank=int(np.argmin(ratios[2:]))+3
        assert rank==row['best_rank'] and ratios[rank-1]==row['best_ratio']
        assert row['uniform_mesh_refinements']==0 and row['boundary_level']==0
        assert abs(row['max_area']-.0012*row['area_fraction'])<1e-15
        maximum_residual=max(maximum_residual,max(artifact['relative_residuals']))
        maximum_gram=max(maximum_gram,row['mass_gram_error'])
        minimum_ratio=min(minimum_ratio,row['best_ratio'])
        per_family[row['search_family']]=per_family.get(row['search_family'],0)+1
    assert set(per_family.values())=={34}
    receipt={'status':'all checks passed; spectra remain floating conforming-Ritz diagnostics',
             'saved_spectra_and_meshes':len(rows),'eigenvalues_per_domain':160,
             'exact_decimal_minimum_gap':.001,'exact_decimal_perimeter_floors_verified':True,
             'minimum_ratio':float(minimum_ratio),'maximum_relative_eigenpair_residual':float(maximum_residual),
             'maximum_mass_gram_error':float(maximum_gram),'families':per_family}
    refinepath=here/'adaptive_refinement.json'
    if refinepath.exists():
        refined=json.loads(refinepath.read_text())
        artifact=np.load(refined['artifact'])
        vals=artifact['eigenvalues'];ratios=artifact['ratios']
        assert len(vals)==512 and np.all(vals[1:]>=vals[:-1])
        assert np.array_equal(vals,np.asarray(refined['eigenvalues']))
        assert np.array_equal(ratios,np.asarray(refined['ratios']))
        assert np.max(np.abs(ratios-refined['area_fraction']*vals/(4*np.arange(1,513))))<1e-12
        winner=next(row for row in rows if row['id']==refined['id'])
        assert refined['geometry']==winner['geometry']
        receipt['refined_spectra_and_meshes']=1
        receipt['refined_count']=512
        receipt['refined_minimum_ratio']=refined['best_ratio']
        receipt['refined_best_rank']=refined['best_rank']
        receipt['refined_maximum_relative_eigenpair_residual']=refined['max_relative_residual']
        receipt['refined_mass_gram_error']=refined['mass_gram_error']
    guardpath=here/'adaptive_guard_results.jsonl'
    if guardpath.exists():
        guards=[json.loads(l)for l in guardpath.read_text().splitlines()]
        assert len(guards)==5
        for guard in guards:
            artifact=np.load(guard['artifact']);parent=np.load(guard['parent_mesh'])
            assert np.array_equal(artifact['p'],parent['p'])
            assert np.array_equal(artifact['t'],parent['t'])
            assert len(artifact['eigenvalues'])==480
            assert np.array_equal(artifact['eigenvalues'],np.asarray(guard['eigenvalues']))
            assert np.array_equal(artifact['ratios'],np.asarray(guard['ratios']))
        receipt['same_mesh_guard_evaluations']=len(guards)
        receipt['same_mesh_guard_count']=480
        receipt['same_mesh_guard_minimum_all_returned_modes']=min(g['best_ratio']for g in guards)
        receipt['same_mesh_guard_minimum_first160']=min(g['first160_minimum']['ratio']for g in guards)
        receipt['total_spectral_evaluations_in_branch']=len(rows)+1+len(guards)
    (here/'adaptive_verification.json').write_text(json.dumps(receipt,indent=2)+'\n')
    print(json.dumps(receipt,indent=2))


if __name__=='__main__':main()
