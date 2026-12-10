"""
Polish a Doppler certificate: keep the W_kappa fixed, re-optimize V (knots 1/32) and mu (knots 1/32)
by an LP on a very dense (q,s) grid with active-set iterations, so that
   V(q) + mu(s)(q^2-s^2) >= 1 - S(q,s) - margin_target   at all dense points,
where S = sum_kappa K_kappa (fixed).  Minimizes int 2q V.
Usage: python3 polish.py in.json out.json [mu_min]
"""
import numpy as np, json, sys, time
import scipy.sparse as sp
from scipy.optimize import linprog
from verify import load_cert
from dop import DopplerDual, hat_eval, cost_weights
from fasteval import FastR, interp, interp_mu
from make_cert import to_cert
from refine2 import local_minima

def kernel_sum(F, Q, S):
    """sum of Doppler kernels only (no V, mu)."""
    R = F(Q, S) + 1.0
    R -= interp(F.V, F.h, Q)
    R -= interp_mu(F.mu, F.hs, S)*(Q*Q - S*S)
    return R

def main(inp, out, mu_min=1/3):
    global Qd, Sd, rhs_d
    d, V, Ws, mu, kap = load_cert(inp)
    qk = np.arange(V.n)*V.h; sk = np.arange(mu.n)*mu.h
    D = DopplerDual(kap, qk, sk)
    x = np.concatenate([V.v] + [W.v for W in Ws] + [mu.v])
    F = FastR(D, x)
    # dense grid (in chunks)
    qs = np.concatenate([np.geomspace(1e-5, 1/64, 60), np.arange(1/64, 2.2, 1/1024)])
    ss = np.concatenate([np.geomspace(1e-6, 1/256, 30), np.arange(1/256, 1+1e-12, 1/1024)])
    Qd, Sd = np.meshgrid(qs, ss, indexing='ij'); Qd = Qd.ravel(); Sd = Sd.ravel()
    # lines along mu knots (s = j/32) with fine q, and along V knots (q = i/32) with fine s
    qf = np.arange(1/32768, 2.2, 1/16384); sf = np.arange(1/32768, 1.0+1e-12, 1/16384)
    for j in range(1, 33):
        Qd = np.concatenate([Qd, qf]); Sd = np.concatenate([Sd, np.full(len(qf), j/32)])
    for i in range(1, int(2.2*32)+1):
        Qd = np.concatenate([Qd, np.full(len(sf), i/32)]); Sd = np.concatenate([Sd, sf])
    print('dense points', len(Qd), flush=True)
    Kd = np.empty(len(Qd))
    for i in range(0, len(Qd), 500000):
        Kd[i:i+500000] = kernel_sum(F, Qd[i:i+500000], Sd[i:i+500000])
    rhs_d = 1.0 - Kd          # need V(q) + mu(s)(q^2-s^2) >= rhs
    nV = len(qk); nmu = len(sk)
    cw = cost_weights(qk)
    c = np.concatenate([cw, np.zeros(nmu)])
    def rows(Q, S):
        n = len(Q); pt = np.arange(n)
        l,wl,wr = hat_eval(qk, Q)
        ls,wsl,wsr = hat_eval(sk, S)
        last = S >= sk[-1]
        ls = np.where(last, nmu-2, ls); wsl = np.where(last, 0.0, wsl); wsr = np.where(last, 1.0, wsr)
        fac = Q*Q - S*S
        r = np.concatenate([pt,pt,pt,pt]); cc = np.concatenate([l, l+1, nV+ls, nV+ls+1])
        v = np.concatenate([wl, wr, fac*wsl, fac*wsr])
        A = sp.csr_matrix((v,(r,cc)), shape=(n, nV+nmu)); A.sum_duplicates(); return A
    # initial active set: current slack small
    cur = np.concatenate([V.v, mu.v])
    Ad_val = lambda y, idx: rows(Qd[idx], Sd[idx]) @ y
    slack = np.empty(len(Qd))
    for i in range(0, len(Qd), 500000):
        idx = np.arange(i, min(i+500000, len(Qd)))
        slack[idx] = Ad_val(cur, idx) - rhs_d[idx]
    act = np.where(slack < 0.003)[0]
    print('initial active', len(act), 'current min slack', slack.min(), flush=True)
    lb = np.concatenate([np.zeros(nV), np.full(nmu, mu_min)])
    ub = np.full(nV+nmu, np.inf); ub[nV-1] = 0
    for it in range(30):
        A = rows(Qd[act], Sd[act])
        t = time.time()
        res = linprog(c, A_ub=-A, b_ub=-rhs_d[act], bounds=np.column_stack([lb,ub]), method='highs')
        y = res.x
        for i in range(0, len(Qd), 500000):
            idx = np.arange(i, min(i+500000, len(Qd)))
            slack[idx] = Ad_val(y, idx) - rhs_d[idx]
        mn = slack.min()
        Vcost = cw@y[:nV]
        # local minima of full R with current (V,mu)
        x2 = x.copy(); x2[:nV] = y[:nV]; x2[len(x)-nmu:] = y[nV:]
        F2 = FastR(D, x2)
        pts = local_minima(F2, np.random.default_rng(100+it), nrand=1500000, nloc=150)
        lm = pts[0][0]
        print('iter', it, 'V cost %.7f'%Vcost, 'dense min %.3e'%mn, 'local min %.3e'%lm, 'rows', len(act), '(%.1fs)'%(time.time()-t), flush=True)
        if mn > -1e-7 and lm > -3e-6: break
        new = np.where(slack < 1e-7)[0]
        # add local minima neighborhoods as extra dense points
        addq=[]; adds=[]
        for (r,q,s) in pts:
            if r < -1e-7:
                for dq in np.linspace(-3e-4,3e-4,7):
                    for ds in np.linspace(-3e-4,3e-4,7):
                        addq.append(max(q+dq,1e-6)); adds.append(min(max(s+ds,1e-6),1.0))
        if addq:
            addq=np.array(addq); adds=np.array(adds)
            Kn = kernel_sum(F, addq, adds)
            n0 = len(Qd)
            Qd = np.concatenate([Qd, addq]); Sd = np.concatenate([Sd, adds]); rhs_d = np.concatenate([rhs_d, 1.0-Kn])
            slack = np.concatenate([slack, np.full(len(addq), -1.0)])
            new = np.union1d(new, np.arange(n0, len(Qd)))
        act = np.union1d(act, new)
    # write certificate with new V, mu
    x2 = x.copy(); x2[:nV] = y[:nV]; x2[len(x)-nmu:] = y[nV:]
    D.x = x2
    kf = d['kappas']
    to_cert(D, [tuple(k) for k in kf], h_den=d['h_den'], path=out)
    Wcost = sum(cost_weights(qk)@W.v for W in Ws)
    print('total cost', Vcost + Wcost, 'old total', cost_weights(qk)@V.v + Wcost, flush=True)

if __name__ == '__main__':
    main(sys.argv[1], sys.argv[2], float(sys.argv[3]) if len(sys.argv) > 3 else 1/3)
