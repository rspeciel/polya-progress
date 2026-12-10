"""Floating feasibility diagnostics for finite fixed-spectrum flow perturbations.
No output is an exact certificate. Reproduce: python3 -B flow_probe.py
"""
import json
from pathlib import Path
import numpy as np
from scipy.optimize import linprog

def base(L):
    x=np.zeros(L)
    x[:4]=[93/23,9,549/23,5347/115]
    n=4*np.arange(1,L+1)-3
    M=2*np.arange(1,L+1)**2-np.arange(1,L+1)
    for k in range(3,L-1):
        x[k+1]=(3*n[k]*x[k]+M[k-1]*x[k-1])/M[k]
    C={}
    for i,j,b in [(0,1,30/19),(0,2,8/19),(1,2,220/19)]+[(k,k+1,2*M[k]) for k in range(2,L-1)]:
        C[i,j]=b/(x[j]-x[i])
    return x,n,C

def run(L):
    x,n,C=base(L)
    X=np.concatenate([x,3*x]); N=len(X)
    old={**C,**{(i+L,j+L):v/3 for (i,j),v in C.items()}}
    edges=[(i,j) for i in range(N) for j in range(i+1,N) if X[i]!=X[j]]
    A=np.zeros((2*N,len(edges)))
    for k,(i,j) in enumerate(edges):
        d=X[j]-X[i]
        A[i,k]=d; A[j,k]=-d
        A[N+i,k]=A[N+j,k]=d*d
    scales=np.maximum(1,np.max(np.abs(A),axis=1)); A/=scales[:,None]
    obj=np.zeros(len(edges)); target=(0,L-1); obj[edges.index(target)]=-1
    bounds=[(-old.get(e,0),None) for e in edges]
    out=linprog(obj,A_eq=A,b_eq=np.zeros(2*N),bounds=bounds,method='highs',options={'dual_feasibility_tolerance':1e-9,'primal_feasibility_tolerance':1e-9})
    record={'L':L,'success':bool(out.success),'message':out.message,'target':target}
    if out.success:
        record.update(target_increment=float(-out.fun),max_scaled_residual=float(np.max(np.abs(A@out.x))),moves=[{'i':i,'j':j,'x_i':float(X[i]),'x_j':float(X[j]),'old':float(old.get((i,j),0)),'delta':float(v)} for (i,j),v in zip(edges,out.x) if abs(v)>1e-10])
    return record

if __name__=='__main__':
    results=[run(L) for L in [4,6,10,16,24]]
    Path(__file__).with_suffix('.json').write_text(json.dumps(results,indent=2))
    for r in results: print({k:v for k,v in r.items() if k!='moves'})
