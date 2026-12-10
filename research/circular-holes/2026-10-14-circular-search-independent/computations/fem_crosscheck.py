#!/usr/bin/env python3
"""Independent FEM replay of the two polynomial-optimized geometries.

Imports the sibling FEM implementation read-only and preserves its exact
source hash, meshes, spectra, and rational feasibility checks for the input
floating coordinates interpreted as dyadic rationals.
"""
import argparse
import hashlib
import importlib.util
import json
import platform
from fractions import Fraction
from pathlib import Path

import numpy as np
import scipy

HERE=Path(__file__).resolve().parent
FEM=HERE.parent.parent/'2026-10-14-high-perimeter-circular-search/computations/circular_fem.py'


def exact_geometry_checks(holes):
    hs=[[Fraction.from_float(float(x)) for x in hole] for hole in holes]
    result={'interpretation':'saved binary64 coordinates interpreted as exact dyadic rationals',
            'outer_squared_margins':[],'pair_squared_margins':[],
            'all_radii_positive':all(h[2]>0 for h in hs)}
    for x,y,r in hs:
        margin=(1-r)**2-x*x-y*y
        assert 0<r<1 and margin>0
        result['outer_squared_margins'].append({'rational':str(margin),'float':float(margin)})
    for i,(x,y,r) in enumerate(hs):
        for u,v,s in hs[:i]:
            margin=(x-u)**2+(y-v)**2-(r+s)**2
            assert margin>0
            result['pair_squared_margins'].append({'rational':str(margin),'float':float(margin)})
    area_fraction=1-sum(h[2]**2 for h in hs)
    assert area_fraction>0
    result['area_fraction_rational']=str(area_fraction)
    result['area_fraction_float']=float(area_fraction)
    result['sum_r_rational']=str(sum(h[2] for h in hs))
    return result


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('--recompute',action='store_true',help='rerun eigensolutions instead of reusing saved artifacts')
    args=parser.parse_args()
    spec=importlib.util.spec_from_file_location('root_circular_fem',FEM)
    fem=importlib.util.module_from_spec(spec)
    spec.loader.exec_module(fem)
    raw=json.loads((HERE/'high_perimeter_optimization.json').read_text())
    environment=dict(python=platform.python_version(),numpy=np.__version__,scipy=scipy.__version__,
                     skfem=fem.skfem.__version__,triangle=fem.triangle.__version__,
                     source=str(FEM),source_sha256=hashlib.sha256(FEM.read_bytes()).hexdigest(),
                     count=512,area_fraction_multiplier=.00035,boundary_level=1)
    output=dict(status='floating conforming P2 FEM diagnostic; exact dyadic input feasibility checked',
                environment=environment,results=[])
    prior_path=HERE/'fem_crosscheck.json'
    prior={r['id']:r for r in json.loads(prior_path.read_text())['results']} if prior_path.exists() else {}
    for outcome in raw['outcomes']:
        polynomial=outcome['refinements'][-1]
        holes=polynomial['holes']
        ident=f"optimized_{len(holes)}_holes"
        case=dict(id=ident,centers=[h[:2] for h in holes],radii=[h[2] for h in holes])
        checks=exact_geometry_checks(holes)
        artifact=HERE/'fem_crosscheck_data'/f'{ident}.npz'
        if not args.recompute and ident in prior and artifact.exists():
            result=prior[ident]['fem']
            assert result['geometry']==case and result['requested_count']==512
        elif not args.recompute and artifact.exists():
            # The first calculation completed and saved its mesh/spectrum, but
            # an int32 in the returned metadata defeated initial serialization.
            # Recover the durable result without repeating its eigensolution.
            old=np.load(artifact)
            mesh=fem.MeshTri(old['p'],old['t'])
            basis=fem.Basis(mesh,fem.ElementTriP2(),intorder=4)
            _,_,info=fem.geometry(case)
            xx=mesh.p[:,mesh.t]
            cross=(xx[0,1]-xx[0,0])*(xx[1,2]-xx[1,0])-(xx[1,1]-xx[1,0])*(xx[0,2]-xx[0,0])
            area_mesh=float(np.sum(abs(cross))/2)
            best=int(np.argmin(old['ratios'][2:]))+2
            result=dict(id=ident,geometry=case,**info,requested_count=len(old['eigenvalues']),
                        dofs=basis.N,free_dofs=len(old['interior']),triangles=mesh.t.shape[1],
                        max_area=.00035*polynomial['area_over_pi'],boundary_level=1,
                        polygon_area=area_mesh,area_loss_fraction=1-area_mesh/(np.pi*info['area_fraction']),
                        best_rank=best+1,best_ratio=float(old['ratios'][best]),
                        best_eigenvalue=float(old['eigenvalues'][best]),
                        max_relative_residual=float(max(old['relative_residuals'])),
                        mass_gram_error=None,mass_gram_check='passed <1e-6 in original solver; exact value was not serialized',
                        elapsed_seconds=None,artifact=str(artifact),
                        eigenvalues=old['eigenvalues'].tolist(),ratios=old['ratios'].tolist(),
                        recovered_after_serialization_failure=True)
        else:
            result=fem.solve(case,HERE/'fem_crosscheck_data',ident,count=512,
                             max_area=.00035*polynomial['area_over_pi'],level=1)
        result.setdefault('solver_source_sha256',environment['source_sha256'])
        result.setdefault('solver_source_path',str(FEM))
        comparison=[]
        for k in [65,125,158,160,512]:
            pvalue=polynomial['eigenvalues'][k-1] if k<=len(polynomial['eigenvalues']) else None
            pratio=polynomial['ratios'][k-1] if k<=len(polynomial['ratios']) else None
            fvalue=result['eigenvalues'][k-1]
            comparison.append(dict(rank=k,polynomial_degree=polynomial['degree'],
                                   polynomial_eigenvalue=pvalue,polynomial_ratio=pratio,
                                   fem_eigenvalue=fvalue,fem_ratio=result['ratios'][k-1],
                                   polynomial_relative_excess=pvalue/fvalue-1 if pvalue else None))
        all_common=[]
        for k in range(1,min(len(polynomial['eigenvalues']),len(result['eigenvalues']))+1):
            pvalue=polynomial['eigenvalues'][k-1]
            fvalue=result['eigenvalues'][k-1]
            all_common.append(dict(rank=k,polynomial_eigenvalue=pvalue,fem_eigenvalue=fvalue,
                polynomial_ratio=polynomial['ratios'][k-1],fem_ratio=result['ratios'][k-1],
                polynomial_relative_excess=pvalue/fvalue-1))
        differences=np.array([r['polynomial_relative_excess'] for r in all_common])
        summary=dict(common_ranks=len(all_common),minimum_relative_difference=float(min(differences)),
                     maximum_relative_difference=float(max(differences)),
                     rank_of_minimum=int(np.argmin(differences))+1,
                     rank_of_maximum=int(np.argmax(differences))+1,
                     max_absolute_difference_through_65=float(max(abs(differences[:65]))))
        output['results'].append(dict(id=ident,exact_input_geometry=checks,
                                      fem=result,comparison=comparison,
                                      all_common_rank_comparisons=all_common,
                                      all_common_rank_summary=summary))
        (HERE/'fem_crosscheck.json').write_text(json.dumps(output,indent=2,
               default=lambda x:x.item() if isinstance(x,np.generic) else str(x))+'\n')
        print(ident,'best_rank',result['best_rank'],'best_ratio',result['best_ratio'],
              'free_dofs',result['free_dofs'],'seconds',result['elapsed_seconds'],flush=True)
        for row in comparison:
            print(row,flush=True)


if __name__=='__main__':
    main()
