#!/usr/bin/env python3
"""Bounded floating search for a convolution-method Pólya obstruction.

Finite angular counts underestimate the true shift upper bound.  A candidate
therefore requires a fresh sign and tail certificate; absence is diagnostic.
"""
import os
for variable in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','VECLIB_MAXIMUM_THREADS'):
    os.environ[variable] = '1'
import json
import math
import time
from pathlib import Path
import numpy as np
from scipy.special import jv, yv

HERE = Path(__file__).resolve().parent
started = time.time()
ranks = list(range(1, 129))+[160, 192, 256, 384, 512, 768, 1024]
radii = np.linspace(.005, .995, 121)
records = []
candidates = []
trivial = tested = 0
for rank in ranks:
    best = None
    for radius in radii:
        k = 2*math.sqrt(rank/(1-radius*radius))
        mu = radius*k
        M = math.ceil(k+20*k**(1/3)+30)
        order = np.arange(M+9)
        Jk,Yk,Jm,Ym = jv(order,k),yv(order,k),jv(order,mu),yv(order,mu)
        # Overflow only in far evanescent orders is assigned its limiting
        # phase. This is a floating diagnostic, not a certified tail decision.
        rk, rm = np.arctan2(Yk,Jk), np.arctan2(Ym,Jm)
        rk, rm = np.where(np.isfinite(rk),rk,-np.pi/2), np.where(np.isfinite(rm),rm,-np.pi/2)
        bk = np.unwrap(rk[::-1])[::-1]/np.pi+.5
        bm = np.unwrap(rm[::-1])[::-1]/np.pi+.5
        D = int(np.dot(np.floor(bk)-np.floor(bm), np.r_[1,np.full(len(order)-1,2)]))
        required = D-rank+1
        tested += 1
        if required <= 0:
            trivial += 1
            continue
        m = np.arange(-M,M+1)
        with np.errstate(over='ignore', invalid='ignore', divide='ignore'):
            outer,inner = Yk/Jk,Ym/Jm
            upper = [int(np.count_nonzero(inner[abs(m)] > outer[abs(m+s)]))
                     for s in range(9)]
        row = dict(rank=rank,radius=float(radius),k=k,mu=mu,
                   disk_difference=D,required_gain=required,
                   minimum_shift_count=min(upper),best_shift=int(np.argmin(upper)),
                   shift_counts=upper,margin=min(upper)-required,M=M)
        if best is None or row['margin'] < best['margin']:
            best = row
        if row['margin'] < 0:
            candidates.append(row)
            print('CANDIDATE',row,flush=True)
    if best:
        records.append(best)
    if rank % 16 == 0:
        print('rank',rank,'tested',tested,'candidates',len(candidates),flush=True)
data = dict(status='ordinary floating diagnostic, no sign or infinite-tail certificate',
            ranks=ranks,radius_grid=dict(left=.005,right=.995,points=121),
            shifts=list(range(9)),tested=tested,trivial_required_gain=trivial,
            positive_required_gain=tested-trivial,candidates=candidates,
            worst_by_rank=records,elapsed_seconds=time.time()-started)
(HERE/'shift_obstruction_search.json').write_text(json.dumps(data,indent=2)+'\n')
print(json.dumps({key:data[key] for key in ['tested','trivial_required_gain','positive_required_gain','candidates','elapsed_seconds']},indent=2))
