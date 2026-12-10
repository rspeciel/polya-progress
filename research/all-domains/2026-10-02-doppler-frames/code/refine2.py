"""
Active-set cutting-plane refinement for the Doppler dual LP.
Keeps only near-active constraint points between rounds (slack < keep_tol), adds violators
from a dense grid and from local minimization, and saves a certificate each round.
Usage: python3 refine2.py outprefix kmax kden mu_min rounds [h_den]
"""
import numpy as np, json, sys, time
from scipy.optimize import minimize
from dop import DopplerDual
from make_cert import grid, to_cert
from fasteval import FastR

def dense_points():
    Q1,S1 = grid(1/256, 1/128)
    qs = np.geomspace(1e-4, 0.25, 300)
    ss = np.arange(1/512, 1+1e-12, 1/512)
    Q2,S2 = np.meshgrid(qs, ss, indexing='ij')
    Q3,S3 = grid(1/512, 1/512, qmax=2.2)
    return np.concatenate([Q1, Q2.ravel(), Q3]), np.concatenate([S1, S2.ravel(), S3])

def local_minima(F, rng, nrand=1500000, nloc=150):
    q = np.concatenate([rng.uniform(0, 2.2, nrand//2), np.exp(rng.uniform(np.log(1e-4), np.log(0.3), nrand//2))])
    s = rng.uniform(1e-3, 1.0, nrand); s = np.where(rng.uniform(size=nrand)<0.03, 1.0, s)
    R = F(q, s)
    idx = np.argsort(R)[:nloc]
    f = lambda z: F(np.array([max(abs(z[0]),1e-6)]), np.array([min(max(abs(z[1]),1e-4),1.0)]))[0]
    pts = []
    for i in idx:
        o = minimize(f, [q[i], s[i]], method='Nelder-Mead', options=dict(xatol=1e-11, fatol=1e-14, maxiter=400))
        pts.append((o.fun, max(abs(o.x[0]),1e-6), min(max(abs(o.x[1]),1e-4),1.0)))
    pts.sort()
    return pts

def run(kappas, kf, prefix, mu_min, rounds, h=1/32, keep_tol=0.03):
    rmax = 3.0 + max(abs(k) for k in kappas)
    qk = np.arange(0, rmax+1e-12, h); sk = np.arange(0, 1.0+1e-12, 1/32)
    D = DopplerDual(kappas, qk, sk)
    Q,S = grid(1/32, 1/32)
    spec = []
    for k in kappas:
        for r in qk[1:]:
            v = r*r - 2*k*r
            if 0 < v <= 1: spec.append(np.sqrt(v))
    spec = np.unique(np.concatenate([np.array(spec), np.arange(1/32, 1+1e-12, 1/32)]))
    qsmall = np.geomspace(1e-3, 0.3, 30)
    Q2,S2 = np.meshgrid(qsmall, spec, indexing='ij')
    Q = np.concatenate([Q,Q2.ravel()]); S = np.concatenate([S,S2.ravel()])
    Qf, Sf = dense_points()
    rng = np.random.default_rng(7)
    hist = []
    for it in range(rounds):
        t0 = time.time()
        val = D.solve(Q, S, mu_min=mu_min, verbose=False)
        x = D.x
        F = FastR(D, x)
        Rf = F(Qf, Sf)
        pts = local_minima(F, rng)
        gmin = min(Rf.min(), pts[0][0])
        cert = '%s_r%02d.json'%(prefix, it)
        to_cert(D, kf, h_den=int(round(1/h)), path=cert)
        print('round %d LP %.7f grid-min %.2e local-min %.2e est-coef %.5f npts %d  (%.0fs)'%(it, val, Rf.min(), pts[0][0], 4*(1+min(gmin,0))/val, len(Q), time.time()-t0), flush=True)
        hist.append((it, val, gmin, cert))
        # active set: keep points with small slack
        Rcur = F(Q, S)
        keep = Rcur < keep_tol
        Q = Q[keep]; S = S[keep]
        idx = np.argsort(Rf)[:6000]; idx = idx[Rf[idx] < -2e-7]
        addq = list(Qf[idx]); adds = list(Sf[idx])
        for (r,q,s) in pts:
            if r < -2e-7:
                for dq in (-1e-4, 0, 1e-4):
                    for ds in (-1e-4, 0, 1e-4):
                        addq.append(max(q+dq, 1e-6)); adds.append(min(max(s+ds, 1e-4), 1.0))
        Q = np.concatenate([Q, np.array(addq)]); S = np.concatenate([S, np.array(adds)])
        if gmin > -2e-6: break
    return hist

if __name__ == '__main__':
    prefix = sys.argv[1]; kmax = int(sys.argv[2]); kden = int(sys.argv[3])
    mu_min = None if sys.argv[4]=='none' else float(sys.argv[4])
    rounds = int(sys.argv[5]); hden = int(sys.argv[6]) if len(sys.argv)>6 else 32
    kf = [(k, kden) for k in range(-kmax, kmax+1)]
    kap = [a/b for a,b in kf]
    run(kap, kf, prefix, mu_min, rounds, h=1/hden)
