#!/usr/bin/env python3
"""Finite-unitary diagnostic of the asymmetric relative-phase correction.

No interval rounding or infinite-operator truncation bound is supplied.
The angular shift is truncated first and exponentiated, yielding an exact
finite unitary in exact arithmetic. Two matrix sizes monitor edge effects.
Run with OPENBLAS_NUM_THREADS=1 and Python -B. Prints JSON; writes no files.
"""
import json
import math
import platform
import time
import numpy as np
import scipy
from scipy.linalg import eigvals
from scipy.special import jv, yv


def phase(t, M):
    order = np.arange(M+1)
    J, Y = jv(order, t), yv(order, t)
    if not np.all(np.isfinite(J)) or not np.all(np.isfinite(Y)):
        raise ArithmeticError("nonfinite Bessel evaluation")
    signs = np.sign(J)
    radial = np.zeros(M+1, dtype=np.int64)
    radial[:-1] = np.cumsum((signs[:-1] != signs[1:])[::-1])[::-1]
    disk_count = radial[0] + 2*radial[1:].sum()
    f = .5+np.arctan2(Y*signs, np.abs(J))/np.pi
    F = float(disk_count+f[0]+2*f[1:].sum())
    norm = np.hypot(J,Y)
    cp = 1-2*(J/norm)**2-2j*(J/norm)*(Y/norm)
    c = np.concatenate((cp[:0:-1],cp))
    return c,F,float(2*np.abs(cp[-20:]-1).sum())


def unitary_translation(x, M):
    # H=-i(U-U*)/2 is unitarily equivalent to the real adjacency matrix
    # with offdiagonals 1/2, diagonalized by the discrete sine transform.
    n=2*M+1
    index=np.arange(1,n+1)
    angles=np.pi*index/(n+1)
    Q=np.sqrt(2/(n+1))*np.sin(np.outer(index,angles))
    D=(-1j)**np.arange(n)
    T=(Q*np.exp(1j*x*np.cos(angles))[None,:])@Q.T
    return D[:,None]*T*D.conj()[None,:]


def probe(name,k,mu,M,eta):
    started=time.perf_counter()
    ck,Fk,tailk=phase(k,M)
    cm,Fm,tailm=phase(mu,M)
    delta=k-mu
    x=eta*delta
    if x==0:
        eigen=cm.conj()*ck
        unitary_defect=0.
        Hdirect=float(np.sum(np.abs(ck-cm)**2))
    else:
        T=unitary_translation(x,M)
        V=cm.conj()[:,None]*(T.conj().T@(ck[:,None]*T))
        eigen=eigvals(V,check_finite=False)
        unitary_defect=float(np.linalg.norm(T.conj().T@T-np.eye(2*M+1),'fro'))
        Hdirect=float(np.linalg.norm(ck[:,None]*T-T*cm[None,:],'fro')**2)
    radial_drift=float(np.max(np.abs(np.abs(eigen)-1)))
    eigen=eigen/np.abs(eigen)
    Hphase=float(np.sum(2*(1-eigen.real)))
    base=Hphase/(3*np.pi)
    extra=float(np.sum((1-eigen.real)*np.maximum(0,-eigen.imag-1/3))/(2*np.pi))
    W=(k*k-mu*mu)/4
    return dict(case=name,k=k,mu=mu,r=mu/k,delta=delta,eta=eta,x=x,
                angular_cutoff=M,dimension=2*M+1,F_difference=Fk-Fm,W=W,
                old_phase_charge=base,extra_phase_charge=extra,
                extra_relative_to_old=extra/base,
                old_count_bound_minus_W=Fk-Fm-base-W,
                new_count_bound_minus_W=Fk-Fm-base-extra-W,
                positive_extra_eigenphases=int(np.count_nonzero(eigen.imag < -1/3)),
                finite_translation_unitarity_frobenius=unitary_defect,
                eigenvalue_modulus_error=radial_drift,
                direct_vs_phase_H_error=abs(Hdirect-Hphase),
                final_twenty_C_minus_I_l1=[tailk,tailm],
                elapsed_seconds=time.perf_counter()-started)


if __name__=='__main__':
    start=time.perf_counter()
    rows=[]
    for name,k,mu,cutoffs in [
        ('anchor',91.43,.205*91.43,(180,240)),
        ('scalar_obstruction',3.85,2.62,(40,60)),
    ]:
        for M in cutoffs:
            for eta in (0.,.5,1.):
                rows.append(probe(name,k,mu,M,eta))
    agreement=[]
    for name in ('anchor','scalar_obstruction'):
        for eta in (0.,.5,1.):
            pair=[r for r in rows if r['case']==name and r['eta']==eta]
            agreement.append(dict(case=name,eta=eta,
                extra_difference=abs(pair[0]['extra_phase_charge']-pair[1]['extra_phase_charge']),
                base_difference=abs(pair[0]['old_phase_charge']-pair[1]['old_phase_charge']),
                count_bound_difference=abs(pair[0]['new_count_bound_minus_W']-pair[1]['new_count_bound_minus_W'])))
    print(json.dumps(dict(status='Floating finite-unitary diagnostic only; no rigorous infinite-operator tail bound or interval certificate.',
        tangency='eta=1 is the contact limit, not a strictly contained hole.',
        python=platform.python_version(),numpy=np.__version__,scipy=scipy.__version__,
        rows=rows,cutoff_agreement=agreement,runtime_seconds=time.perf_counter()-start),indent=2))
