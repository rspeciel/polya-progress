"""
Build a Doppler-multishift certificate:
  1. cutting-plane dual LP (sampled constraints, refined on a fine grid),
  2. round all data to dyadic rationals N/2^30 (V,W rounded down, mu to nearest),
  3. save JSON.
Usage: python3 make_cert.py out.json kmax_num kden [mu_min]
"""
import numpy as np, json, sys, time
from dop import DopplerDual, hat_eval
SCALE = 30

def grid(dq, ds, qmax=2.4, qmin=None):
    qs = np.arange(dq/2 if qmin is None else qmin, qmax, dq); ss = np.arange(ds, 1.0+1e-12, ds)
    Q,S = np.meshgrid(qs, ss, indexing='ij'); return Q.ravel(), S.ravel()

def build(kappas, h=1/32, rmax=None, iters=8, mu_min=1/3, tol=2e-6, verbose=True, fine=(1/256,1/128)):
    if rmax is None: rmax = 3.0 + max(abs(k) for k in kappas)
    qk = np.arange(0, rmax+1e-12, h)
    sk = np.arange(0, 1.0+1e-12, 1/32)
    D = DopplerDual(kappas, qk, sk)
    Q,S = grid(1/32, 1/32)
    # add points near q=0 and near s=0
    Q2,S2 = grid(1/512, 1/32, qmax=1/16, qmin=1/1024)
    Q = np.concatenate([Q,Q2]); S = np.concatenate([S,S2])
    Qf,Sf = grid(*fine)
    Qf2,Sf2 = grid(1/4096, 1/256, qmax=1/16, qmin=1/8192)
    Qf = np.concatenate([Qf,Qf2]); Sf = np.concatenate([Sf,Sf2])
    for it in range(iters):
        val = D.solve(Q,S, mu_min=mu_min, verbose=False)
        R = D.evalR(D.x, Qf, Sf)
        mn = R.min()
        if verbose:
            print('iter',it,'LP %.6f'%val,'fine-min %.2e'%mn,'est coef %.5f'%(4*(1+min(mn,0))/val), 'npts', len(Q), flush=True)
        if mn > -tol: break
        idx = np.argsort(R)[:4000]
        idx = idx[R[idx] < -tol/4]
        Q = np.concatenate([Q, Qf[idx]]); S = np.concatenate([S, Sf[idx]])
    return D, val, mn

def to_cert(D, kappas_frac, h_den=32, path='cert.json'):
    x = D.x
    nV, nW, nk = D.nV, D.nW, D.nk
    V = x[:nV]; W = x[nV:nV+nk*nW].reshape(nk,nW); mu = x[nV+nk*nW:]
    sc = 2.0**SCALE
    Vi = np.floor(np.maximum(V,0)*sc).astype(np.int64); Vi[-1]=0
    Wi = np.floor(np.maximum(W,0)*sc).astype(np.int64); Wi[:,-1]=0
    mui = np.round(mu*sc).astype(np.int64)
    d = dict(scale=SCALE, h_num=1, h_den=h_den, hs_num=1, hs_den=32,
             kappas=[list(k) for k in kappas_frac],
             V=[int(v) for v in Vi], W=[[int(v) for v in w] for w in Wi], mu=[int(v) for v in mui])
    json.dump(d, open(path,'w'))
    return d

if __name__ == '__main__':
    out = sys.argv[1]; kmax = int(sys.argv[2]); kden = int(sys.argv[3])
    mu_min = (None if sys.argv[4]=='none' else float(sys.argv[4])) if len(sys.argv) > 4 else 1/3
    kf = [(k, kden) for k in range(-kmax, kmax+1)]
    kap = [a/b for a,b in kf]
    D, val, mn = build(kap, mu_min=mu_min)
    to_cert(D, kf, path=out)
    print('saved', out, 'LP', val, 'fine-min', mn)
