#!/usr/bin/env python3
"""Check requested-eigenpair prefix stability on the SAME saved FEM meshes.

Agreement cannot certify that all lowest FE modes were recovered. This check
was added after a sibling audit found good residuals despite missed clustered
modes in an ARPACK solve on another geometry.
"""
import hashlib
import importlib.util
import json
import platform
from pathlib import Path

import numpy as np
import scipy

HERE=Path(__file__).resolve().parent
FEM=HERE.parent.parent/'2026-10-14-high-perimeter-circular-search/computations/circular_fem.py'


def compare(first,second,count):
    a=np.array(first[:count])
    b=np.array(second[:count])
    differences=a/b-1
    return dict(count=count,max_absolute_relative_difference=float(max(abs(differences))),
                rank_of_maximum=int(np.argmax(abs(differences)))+1,
                minimum_relative_difference=float(min(differences)),
                maximum_relative_difference=float(max(differences)),
                relative_differences=differences.tolist())


def main():
    spec=importlib.util.spec_from_file_location('guard_circular_fem',FEM)
    fem=importlib.util.module_from_spec(spec)
    spec.loader.exec_module(fem)
    reference=json.loads((HERE/'fem_crosscheck.json').read_text())
    output=dict(status='floating prefix-stability guard; no lowest-spectrum completeness certificate',
                source=str(FEM),source_sha256=hashlib.sha256(FEM.read_bytes()).hexdigest(),
                environment=dict(python=platform.python_version(),numpy=np.__version__,scipy=scipy.__version__,
                                 skfem=fem.skfem.__version__,triangle=fem.triangle.__version__),results=[])
    for old in reference['results']:
        initial=old['fem']
        case=initial['geometry']
        runs=[]
        for count in [192,384]:
            tag=f"{case['id']}_guard_{count}"
            result=fem.solve(case,HERE/'fem_prefix_guard_data',tag,count=count,
                             max_area=initial['max_area'],level=initial['boundary_level'],
                             mesh_path=initial['artifact'])
            saved=np.load(result['artifact'])
            original=np.load(initial['artifact'])
            assert np.array_equal(saved['p'],original['p'])
            assert np.array_equal(saved['t'],original['t'])
            result['same_saved_mesh_verified']=True
            result['compare_first160_with_512']=compare(result['eigenvalues'],initial['eigenvalues'],160)
            result['compare_all_common_with_512']=compare(result['eigenvalues'],initial['eigenvalues'],count)
            runs.append(result)
            print(tag,'first160 relative difference',result['compare_first160_with_512']['max_absolute_relative_difference'],
                  'all common',result['compare_all_common_with_512']['max_absolute_relative_difference'],flush=True)
        output['results'].append(dict(id=case['id'],reference512_artifact=initial['artifact'],runs=runs,
               compare_192_with_384=compare(runs[0]['eigenvalues'],runs[1]['eigenvalues'],192)))
        (HERE/'fem_prefix_guard.json').write_text(json.dumps(output,indent=2,
               default=lambda x:x.item() if isinstance(x,np.generic) else str(x))+'\n')


if __name__=='__main__':
    main()
