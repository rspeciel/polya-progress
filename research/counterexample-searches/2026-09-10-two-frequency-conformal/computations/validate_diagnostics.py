"""Finite eigensolver diagnostics. No interval/continuum error certificate."""
import argparse
import json
from pathlib import Path
import numpy as np
from scipy.linalg import eigh
from threadpoolctl import threadpool_limits
from solver import assemble


def check(data):
    mats=assemble(80,12,.45,.45,102)
    vals=[];checks=[]
    with threadpool_limits(limits=1):
        for M in mats:
            e,V=eigh(M,driver='evd',check_finite=False)
            vals.extend(1/e)
            inds=np.unique(np.r_[np.argsort(abs(e-1/2427.0873618093806))[:4],len(e)-1])
            U=V[:,inds];res=M@U-U*e[inds]
            checks.append({'dimension':len(M),'eigenvalue_indices_zero_based':inds.tolist(),
                'max_absolute_residual':float(np.max(np.linalg.norm(res,axis=0))),
                'relative_residual_to_mass_norm':float(np.max(np.linalg.norm(res,axis=0))/e[-1]),
                'orthogonality_error':float(np.linalg.norm(U.T@U-np.eye(len(inds)),ord=2))})
    old=np.load(data/'two_m12_P80.npz')['eigenvalues'];vals=np.sort(vals)
    result={'comparison':'independent LAPACK drivers evr and evd on full P80 space',
        'max_relative_difference_first800':float(np.max(abs(old[:800]-vals[:800])/old[:800])),
        'max_relative_difference_all':float(np.max(abs(old-vals)/old)),
        'checks':checks,'status':'floating diagnostics only'}
    assert result['max_relative_difference_first800']<1e-9
    assert max(c['relative_residual_to_mass_norm'] for c in checks)<1e-10
    return result,vals


if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--data',type=Path,default=Path(__file__).parent/'data')
    p.add_argument('--output-dir',type=Path,default=Path(__file__).parent/'replay_checks')
    args=p.parse_args();r,v=check(args.data);args.output_dir.mkdir(parents=True,exist_ok=True)
    (args.output_dir/'eigensolver_check.json').write_text(json.dumps(r,indent=2)+'\n')
    np.savez_compressed(args.output_dir/'eigensolver_check.npz',evd_eigenvalues=v)
    print(json.dumps(r,indent=2))
