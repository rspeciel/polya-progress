#!/usr/bin/env python3
"""Reproduce the floating sparse-factorization comparison, not a certificate.

Requires NumPy and SciPy. Run with one BLAS thread, e.g.
  OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python benchmark_cr.py
The default patch is positive at the test threshold. These timings must not
be extrapolated to certified indefinite inertia or to all geometric masks.
"""
import argparse
import gc
import json
import time
import numpy as np
import scipy
from scipy.sparse import coo_matrix, eye, diags
from scipy.sparse.linalg import splu

parser=argparse.ArgumentParser()
parser.add_argument("--side",type=int,default=350)
args=parser.parse_args()
n=args.side
assert n>=2
count=n*n
up=[]; down=[]
for i in range(n):
    for j in range(n):
        v=i*n+j
        up.append(v); down.append(v)
        if i:
            up.append(v); down.append((i-1)*n+j)
        if j:
            up.append(v); down.append(i*n+j-1)
up=np.asarray(up); down=np.asarray(down)
edges=len(up)
C=coo_matrix((np.ones(edges),(up,down)),shape=(count,count)).tocsr()
du=np.asarray(C.sum(axis=1)).ravel()
dd=np.asarray(C.sum(axis=0)).ravel()
h=1/640
epsilon=h*h/4
rows=np.concatenate((up,count+down))
cols=np.tile(np.arange(edges),2)
B=coo_matrix((np.ones(2*edges),(rows,cols)),shape=(2*count,edges)).tocsr()

def factor_record(A,assembly_seconds):
    A=A.tocsc()
    start=time.perf_counter()
    lu=splu(A,permc_spec="MMD_AT_PLUS_A",diag_pivot_thresh=0.0,
            options={"SymmetricMode":True})
    factor_seconds=time.perf_counter()-start
    nnz=lu.L.nnz+lu.U.nnz
    stored=sum(x.nbytes for X in (lu.L,lu.U)
               for x in (X.data,X.indices,X.indptr))
    rhs=np.ones(A.shape[0])
    start=time.perf_counter()
    solution=lu.solve(rhs)
    solve_seconds=time.perf_counter()-start
    residual=np.linalg.norm(A@solution-rhs,np.inf)
    rownorm=np.asarray(abs(A).sum(axis=1)).max()
    scaled=residual/(rownorm*np.linalg.norm(solution,np.inf)
                     +np.linalg.norm(rhs,np.inf))
    record={"unknowns":A.shape[0],"matrix_nnz":A.nnz,
            "assembly_seconds":assembly_seconds,
            "factor_seconds":factor_seconds,
            "factor_nnz":nnz,"factor_stored_bytes":stored,
            "solve_seconds":solve_seconds,
            "scaled_infinity_residual":float(scaled)}
    del lu
    return record

start=time.perf_counter()
A=(6-epsilon)*eye(edges,format="csc")-(B.T@B).tocsc()
assembly=time.perf_counter()-start
cr=factor_record(A,assembly)
del A; gc.collect()
start=time.perf_counter()
S=diags(6-dd-epsilon)-(C.T@diags(1/(6-du-epsilon))@C)
assembly=time.perf_counter()-start
schur=factor_record(S,assembly)
print(json.dumps({"scope":"Floating kernel benchmark; not certified inertia",
                  "numpy":np.__version__,"scipy":scipy.__version__,
                  "patch_side":n,"triangles":2*count,
                  "interior_edges":edges,"h":h,"test_r":1,
                  "cr":cr,"scalar_schur":schur,
                  "factor_speedup":cr["factor_seconds"]/schur["factor_seconds"]},
                 indent=2))

