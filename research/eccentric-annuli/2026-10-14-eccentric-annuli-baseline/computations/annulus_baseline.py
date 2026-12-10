#!/usr/bin/env python3
"""Separated floating-point spectra and position-independent disk screens.

Diagnostic roots, not interval eigenvalue enclosures. Retains angular/radial
labels and exact multiplicities. Run with --stage broad, optimize, or verify.
"""
import os
for key in ('OPENBLAS_NUM_THREADS', 'OMP_NUM_THREADS', 'VECLIB_MAXIMUM_THREADS'):
    os.environ[key] = '1'
import argparse
import json
import math
import time
from pathlib import Path
import numpy as np
import scipy
from scipy.special import jv, yv, jn_zeros
from scipy.optimize import brentq, minimize_scalar

HERE = Path(__file__).resolve().parent
CAPS = [100, 256, 512, 1000, 2000]

def spectrum(r, count=2000, step=.25):
    if r == 0:
        return disk_spectrum(count)
    h = 1-r
    # Min-max upper bound from sine(rho) times angular Fourier modes. The
    # transformed radial potential is (m^2-1/4)/rho^2; replace by m^2/r^2.
    upper = min(math.hypot(n*math.pi/h, math.ceil((count/n-1)/2)/r)
                for n in range(1, int(math.sqrt(count))+2))
    weyl = ((1+r)+math.sqrt((1+r)**2+4*(1-r*r)*(count+30)))/(1-r*r)
    cutoff = min(upper*(1+1e-10), weyl*1.15+math.pi/h)
    for attempt in range(4):
        roots = []
        mmax = int(math.sqrt(max(0., cutoff**2-(math.pi/h)**2+.25)))+1
        for m in range(mmax+1):
            # m=0 has negative radial potential. For every m, lambda>=m^2
            # follows directly in polar coordinates. Positive radial potential
            # gives the stronger starting point for m>=1.
            lower = max(.001, m, math.sqrt((math.pi/h)**2+m*m-.25)
                        if m else .001)
            if lower >= cutoff:
                continue
            grid = np.arange(lower, cutoff+step, step)
            grid[-1] = cutoff
            def det(t):
                ji, yi = jv(m, r*t), yv(m, r*t)
                scale = np.maximum(np.abs(ji), np.abs(yi))
                with np.errstate(invalid='ignore'):
                    yscaled = np.where(np.isinf(yi), np.sign(yi), yi/scale)
                return jv(m,t)*yscaled-yv(m,t)*(ji/scale)
            values = det(grid)
            if not np.isfinite(values).all():
                raise RuntimeError((r,m,'nonfinite Bessel determinant grid'))
            indices = np.flatnonzero(np.signbit(values[:-1]) != np.signbit(values[1:]))
            for n, i in enumerate(indices, 1):
                if not np.isfinite(values[i:i+2]).all():
                    raise RuntimeError((r,m,'nonfinite Bessel determinant'))
                t = brentq(det, grid[i], grid[i+1], xtol=2e-12, rtol=1e-14)
                for parity in range(1 if m == 0 else 2):
                    roots.append((t*t, m, n, parity))
        roots.sort()
        if len(roots) >= count:
            return np.asarray(roots[:count])
        cutoff *= 1.2
    raise RuntimeError((r,count,len(roots)))

def disk_spectrum(count):
    cutoff = 2*math.sqrt(count)+5
    roots = []
    for m in range(int(cutoff)+1):
        zz = jn_zeros(m, int(cutoff/math.pi)+3)
        for n,z in enumerate(zz[zz<=cutoff],1):
            roots.extend([(z*z,m,n,parity) for parity in range(1 if m==0 else 2)])
    return np.asarray(sorted(roots)[:count])

def summaries(r, modes):
    lam = modes[:,0]
    ratio = (1-r*r)*lam/(4*np.arange(1,len(lam)+1))
    return [{"cap":cap,"r":float(r),"k":int(np.argmin(ratio[:cap])+1),
             "ratio":float(np.min(ratio[:cap])),
             "relative_gap":float(np.min(ratio[:cap])-1),
             "deficit":float((np.argmin(ratio[:cap])+1)*(np.min(ratio[:cap])-1)),
             "lambda":float(lam[np.argmin(ratio[:cap])]),
             "m":int(modes[np.argmin(ratio[:cap]),1]),
             "n":int(modes[np.argmin(ratio[:cap]),2])}
            for cap in CAPS if cap<=len(lam)]

def disk_screen(radii, cap=2000):
    # Count all Bessel zeros through the largest outer threshold. Avoid an
    # enormous spectrum in the very thin tail; these rows are computed alone.
    output=[]
    for r in radii:
        thresholds = 4*np.arange(1,cap+1)/(1-r*r)
        cutoff = math.sqrt(thresholds[-1])
        zeros=[]
        for m in range(int(cutoff)+1):
            z=jn_zeros(m,int(cutoff/math.pi)+2)
            z=z[z<=cutoff]
            zeros.extend(np.repeat(z*z,1 if m==0 else 2))
        zeros=np.sort(zeros)
        outer=np.searchsorted(zeros,thresholds,side='right')
        inner=np.searchsorted(zeros,r*r*thresholds,side='right')
        remaining=np.flatnonzero(outer-inner>=np.arange(1,cap+1))+1
        output.append({'r':float(r),'cap':cap,'remaining_ranks':remaining.tolist(),
            'remaining_count':int(len(remaining)),
            'maximum_needed_negative_index':int(max(0,np.max(outer-inner-np.arange(1,cap+1)+1))),
            'closest_disk_pole_relative_distance':float(np.min(np.abs(
                zeros[np.minimum(np.searchsorted(zeros,thresholds),len(zeros)-1)]-thresholds)/thresholds))})
    return output

def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('--stage',choices=['broad','extras','optimize','verify','screen'],default='broad')
    args=parser.parse_args()
    start=time.time()
    if args.stage in ('broad','extras'):
        radii=np.unique(np.r_[0,.001,.005,.01,.025,.05,.075,.1,.125,.1437762132,
                           np.arange(.15,.951,.01),.96,.97,.98,.99,.995,.999])
        if args.stage=='extras':
            radii=np.array([.145,.175,.925,.975])
        rows=[]
        for r in radii:
            modes=spectrum(float(r))
            np.savez_compressed(HERE/f'spectrum_r{r:.10f}.npz',r=r,modes=modes)
            row={'r':float(r),'summaries':summaries(r,modes)}
            rows.append(row)
            (HERE/f'{args.stage}.json').write_text(json.dumps(rows,indent=2)+'\n')
            print(json.dumps({'elapsed':round(time.time()-start,2),**row}),flush=True)
    elif args.stage=='screen':
        radii=np.unique(np.r_[.05,.1,.1437762132,np.arange(.15,.951,.025),.96,.97,.98,.99])
        rows=disk_screen(radii)
        (HERE/'disk_screen.json').write_text(json.dumps(rows,indent=2)+'\n')
        print(json.dumps([{k:v for k,v in row.items() if k!='remaining_ranks'} for row in rows]))
    elif args.stage=='optimize':
        broad=json.loads((HERE/'broad.json').read_text())
        out=[]
        for cap in CAPS:
            rows=sorted([s for row in broad for s in row['summaries'] if s['cap']==cap],key=lambda s:s['ratio'])
            seeds=[]
            for row in rows:
                if row['r']<=0 or row['r']>.98: continue
                if all(abs(row['r']-x)>.025 for x in seeds): seeds.append(row['r'])
                if len(seeds)==5: break
            records=[]
            for seed in seeds:
                def fun(r):
                    modes=spectrum(r,cap)
                    return np.min((1-r*r)*modes[:,0]/(4*np.arange(1,cap+1)))
                opt=minimize_scalar(fun,bounds=(max(.0001,seed-.02),min(.99,seed+.02)),
                                    method='bounded',options={'xatol':2e-8,'maxiter':45})
                modes=spectrum(opt.x,cap)
                record=summaries(opt.x,modes)[-1]
                record['seed']=seed
                records.append(record)
                print(json.dumps(record),flush=True)
            out.append({'cap':cap,'records':records,'best':min(records,key=lambda s:s['ratio'])})
            (HERE/'optimized.json').write_text(json.dumps(out,indent=2)+'\n')
    else:
        opt=json.loads((HERE/'optimized.json').read_text())
        records=[]
        for item in opt:
            row=item['best'];r=row['r'];cap=row['cap']
            a=spectrum(r,cap,.25);b=spectrum(r,cap,.137)
            record={**row,'max_abs_lambda_difference':float(np.max(abs(a[:,0]-b[:,0]))),
                    'max_relative_lambda_difference':float(np.max(abs(a[:,0]/b[:,0]-1))),
                    'identical_labels':bool(np.array_equal(a[:,1:],b[:,1:]))}
            np.savez_compressed(HERE/f'optimum_cap{cap}.npz',r=r,modes=a,repeat_modes=b)
            records.append(record)
        (HERE/'verification.json').write_text(json.dumps({'records':records,'scipy':scipy.__version__,
            'numpy':np.__version__,'elapsed_seconds':time.time()-start},indent=2)+'\n')
        print(json.dumps(records,indent=2))

if __name__=='__main__':
    main()
