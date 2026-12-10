"""Fast (non-rigorous) evaluation of R(q,s) for Doppler certificate data given as x-vector of DopplerDual."""
import numpy as np

def interp(vals, h, x):
    t = x/h
    l = np.floor(t).astype(np.int64)
    fr = t - l
    n = len(vals)
    ok = (x >= 0) & (l < n-1)
    lc = np.clip(l, 0, n-2)
    return np.where(ok, vals[lc]*(1-fr) + vals[lc+1]*fr, 0.0)

def interp_mu(vals, h, x):
    t = x/h
    l = np.floor(t).astype(np.int64)
    n = len(vals)
    lc = np.clip(l, 0, n-2)
    fr = t - lc
    return vals[lc]*(1-fr) + vals[lc+1]*fr

class FastR:
    def __init__(self, D, x):
        self.D = D
        nV, nW, nk = D.nV, D.nW, D.nk
        self.V = x[:nV]; self.W = x[nV:nV+nk*nW].reshape(nk, nW); self.mu = x[nV+nk*nW:]
        self.h = D.qk[1]-D.qk[0]; self.hs = D.sk[1]-D.sk[0]
        self.kap = np.array(D.kappas)
        self.active = [k for k in range(nk) if self.W[k].max() > 0]
    def __call__(self, Q, S):
        R = interp(self.V, self.h, Q)
        for k in self.active:
            kp = self.kap[k]; W = self.W[k]
            a = np.sqrt(kp*kp + S*S); B = a+kp; Bp = a-kp
            g = lambda r: np.where(r > 0, r**3*interp(W, self.h, np.maximum(r,0)), 0.0)
            with np.errstate(divide='ignore', invalid='ignore'):
                t = (g(Q+B) + np.where(Q < B, g(B-Q), 0.0))/(2*Q*a*B) + np.where(Q > Bp, g(Q-Bp), 0.0)/(2*Q*a*Bp)
            R = R + np.nan_to_num(t, nan=0.0, posinf=1e300)
        R = R + interp_mu(self.mu, self.hs, S)*(Q*Q - S*S)
        return R - 1.0
