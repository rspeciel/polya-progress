"""Floating-point, mass-filtered conforming subspace calculations.

The original strip bases become nearly linearly dependent.  We discard
numerical mass eigendirections <= mass_cut, rather than solve a numerically
indefinite generalized problem.  This restricts the trial space; it does not
supply a continuum exclusion or a numerical certificate.
"""
import numpy as np
from scipy.linalg import eigh

def stable_spectrum(K,M,emax,mass_cut=1e-7):
    vals,U=eigh(M,check_finite=False,driver='evd')
    keep=vals>mass_cut
    W=U[:,keep]/np.sqrt(vals[keep])[None,:]
    Kr=W.conj().T@K@W
    Mr=W.conj().T@M@W
    Kr=(Kr+Kr.conj().T)/2;Mr=(Mr+Mr.conj().T)/2
    ev=eigh(Kr,Mr,subset_by_value=(-np.inf,emax),check_finite=False,
            eigvals_only=True,driver='gvx')
    if len(ev) and ev[0]<=0:
        raise ArithmeticError('Nonpositive computed Ritz value; reject this solve.')
    return ev, {'retained':int(np.sum(keep)), 'nominal':len(vals),
                'min_original_mass':float(vals[0]),
                'min_retained_mass':float(vals[keep][0]),
                'mass_orthogonality_error':float(np.max(abs(Mr-np.eye(sum(keep)))))}
