"""Exploratory circular-obstacle scattering determinants; no interval certification."""
from __future__ import annotations
import argparse
import json
from pathlib import Path
import numpy as np
from scipy.special import jv, hankel1
from scipy.linalg import solve
from threadpoolctl import threadpool_limits


def interaction_matrix(s: float, centers: np.ndarray, radii: np.ndarray, order: int):
    """Fourier matrix of Q Q_diag^{-1}. Orders range from -order to order."""
    orders = np.arange(-order, order + 1)
    width = len(orders)
    size = width * len(centers)
    mat = np.eye(size, dtype=complex)
    js = [jv(orders, s*a) for a in radii]
    hs = [hankel1(orders, s*a) for a in radii]
    hcache = {}
    diff = orders[None, :] - orders[:, None]
    all_diff = np.arange(-2*order, 2*order+1)
    for i, ci in enumerate(centers):
        for j, cj in enumerate(centers):
            if i == j:
                continue
            z = complex(*(ci-cj))
            if abs(z) <= radii[i] + radii[j]:
                raise ValueError('The closed disks must be disjoint.')
            diff = orders[None, :] - orders[:, None]
            # Graf addition for outgoing multipoles at center j about center i.
            key = round(abs(z), 12)
            if key not in hcache:
                hcache[key] = hankel1(all_diff, s*abs(z))
            u = hcache[key][diff+2*order] * np.exp(1j*diff*np.angle(z))
            block = (js[i][:, None] * u) / hs[j][None, :]
            mat[i*width:(i+1)*width, j*width:(j+1)*width] = block
    if not np.isfinite(mat).all():
        raise FloatingPointError('Nonfinite interaction matrix.')
    return mat, orders, js, hs


def determinant_at(s, centers, radii, order):
    mat, _, _, _ = interaction_matrix(s, centers, radii, order)
    sign, logabs = np.linalg.slogdet(mat)
    return np.angle(sign), logabs


def direct_scattering(s, centers, radii, order, far_order):
    mat, orders, js, hs = interaction_matrix(s, centers, radii, order)
    far_orders = np.arange(-far_order, far_order+1)
    bparts = []
    cparts = []
    for c, a, jj, hh in zip(centers, radii, js, hs):
        z = complex(*c)
        diff = far_orders[None, :] - orders[:, None]
        b = jv(diff, s*abs(z))*np.exp(1j*diff*np.angle(z))
        bparts.append(jj[:, None]*b)
        cparts.append(b.conj().T / hh[None, :])
    out = solve(mat, -np.vstack(bparts))
    smat = np.eye(len(far_orders), dtype=complex) + 2*np.hstack(cparts)@out
    err = np.linalg.norm(smat.conj().T@smat-np.eye(len(far_orders)), 2)
    sign, _ = np.linalg.slogdet(smat)
    return np.angle(sign), float(err)


def sweep(centers, radii, frequencies, order):
    args=[]; logabs=[]
    for s in frequencies:
        aa,ll=determinant_at(float(s), centers, radii, order)
        args.append(aa); logabs.append(ll)
    args=np.unwrap(np.asarray(args))
    # These sweeps start sufficiently near zero that the chosen determinant
    # argument lies on the branch limiting to zero. This is NOT certified.
    disk=np.zeros(len(frequencies))
    for a in radii:
        h=hankel1(np.arange(0,order+1)[None,:], frequencies[:,None]*a)
        phases=np.unwrap(np.angle(h),axis=0)+np.pi/2
        disk+=(phases[:,0]+2*np.sum(phases[:,1:],axis=1))/np.pi
    total=disk+args/np.pi
    area_budget=sum(radii*radii)*frequencies**2/4
    return dict(frequency=frequencies,phase=total,independent_phase=disk,
                interaction=args/np.pi,deficit=total-area_budget,
                ratio=total/area_budget,logabs=np.array(logabs))


def main():
    p=argparse.ArgumentParser()
    p.add_argument('--order',type=int,default=30)
    p.add_argument('--step',type=float,default=.02)
    p.add_argument('--max',type=float,default=10)
    p.add_argument('--out',default='two_disks')
    args=p.parse_args()
    fs=np.unique(np.r_[np.geomspace(.02,.2,60),np.arange(.2,args.max+args.step/2,args.step)])
    summaries=[]
    with threadpool_limits(limits=1):
        for d in [2.05,2.2,2.5,3.,4.]:
            cs=np.array([[-d/2,0],[d/2,0]])
            rr=np.ones(2)
            result=sweep(cs,rr,fs,args.order)
            j=int(np.argmin(result['ratio'][fs>=.5]))+np.where(fs>=.5)[0][0]
            row=dict(distance=d,order=args.order,step=args.step,
                     frequency_at_min_ratio=float(fs[j]),min_ratio=float(result['ratio'][j]),
                     deficit_at_min_ratio=float(result['deficit'][j]),
                     min_deficit_above_point5=float(np.min(result['deficit'][fs>=.5])),
                     interaction_range=[float(result['interaction'].min()),float(result['interaction'].max())])
            checks=[]
            for s in [.5,2.,5.,10.]:
                if s>args.max: continue
                arg,unit=direct_scattering(s,cs,rr,args.order,int(np.ceil(s*(d/2+1)+18)))
                # Check determinant identity modulo 2pi independently.
                aa,_=determinant_at(s,cs,rr,args.order)
                hh=hankel1(np.arange(0,args.order+1),s)
                disk_arg=(np.angle(hh[0])+np.pi/2)+2*np.sum(np.angle(hh[1:])+np.pi/2)
                predicted=-4*disk_arg-2*aa
                phase_error=float(abs(np.angle(np.exp(1j*(arg-predicted)))))
                checks.append(dict(s=s,unitarity_error=unit,determinant_phase_error=phase_error))
            row['direct_checks']=checks
            summaries.append(row)
            stem=f'{args.out}_d{str(d).replace(".","p")}_m{args.order}'
            np.savez_compressed(stem+'.npz',**result)
            print(json.dumps(row),flush=True)
        Path(args.out+'_summary.json').write_text(json.dumps(summaries,indent=2))

if __name__=='__main__':
    main()
