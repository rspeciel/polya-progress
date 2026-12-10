"""
Rigorous branch-and-bound verifier for the Doppler-multishift scalar certificate.

Certificate data (all knot values integers N meaning N/2^SCALE):
  h = 1/32 knots for V and W_kappa on [0, r_max]  (last value 0, function 0 beyond)
  mu: knots j/32 on [0,1]
  kappas: list of dyadic rationals (given as numerator/denominator)
Claim verified:  R(q,s) := V(q) + sum_k K_k(q,s) + mu(s)(q^2-s^2) - 1 >= -delta
for all 0<q, 0<s<=1, where
  a = sqrt(kappa^2+s^2), B=a+kappa, B'=a-kappa, g(r)=r^3 W(r),
  K = [g(q+B) + g(B-q) 1_{q<B}] / (2 q a B) + g(q-B') 1_{q>B'} / (2 q a B').
Floating point with outward rounding (np.nextafter) at every operation.
"""
import numpy as np, json, sys, time
from fractions import Fraction

INF = np.inf
def rd(x): return np.nextafter(x, -INF)
def ru(x): return np.nextafter(x, INF)

class Spline:
    """piecewise linear on knots j*h, j=0..n-1, value 0 beyond last knot (last value must be 0)."""
    def __init__(self, vals, h, zero_beyond=True):
        self.v = np.asarray(vals, dtype=float)   # exact dyadic values
        self.h = h; self.n = len(self.v)
        self.zero_beyond = zero_beyond
        self._build_rmq()
    def _build_rmq(self):
        n = self.n
        self.mn = [self.v.copy()]; self.mx = [self.v.copy()]
        k = 1
        while (1 << k) <= n:
            prev_mn = self.mn[-1]; prev_mx = self.mx[-1]
            L = n - (1 << k) + 1
            self.mn.append(np.minimum(prev_mn[:L], prev_mn[(1 << (k-1)):(1 << (k-1))+L]))
            self.mx.append(np.maximum(prev_mx[:L], prev_mx[(1 << (k-1)):(1 << (k-1))+L]))
            k += 1
    def range_min(self, j1, j2):
        """min of knot values over indices [j1,j2] (inclusive); +inf if empty. vectorized."""
        out = np.full(j1.shape, INF)
        ok = j1 <= j2
        if ok.any():
            a = j1[ok]; b = j2[ok]
            ln = b - a + 1
            k = np.floor(np.log2(ln)).astype(int)
            # fix potential log2 rounding
            k = np.where((1 << (k+1)) <= ln, k+1, k)
            k = np.where((1 << k) > ln, k-1, k)
            res = np.empty(len(a))
            for kk in np.unique(k):
                m = k == kk
                tab = self.mn[kk]
                res[m] = np.minimum(tab[a[m]], tab[b[m] - (1 << kk) + 1])
            out[ok] = res
        return out
    def range_max(self, j1, j2):
        out = np.full(j1.shape, -INF)
        ok = j1 <= j2
        if ok.any():
            a = j1[ok]; b = j2[ok]
            ln = b - a + 1
            k = np.floor(np.log2(ln)).astype(int)
            k = np.where((1 << (k+1)) <= ln, k+1, k)
            k = np.where((1 << k) > ln, k-1, k)
            res = np.empty(len(a))
            for kk in np.unique(k):
                m = k == kk
                tab = self.mx[kk]
                res[m] = np.maximum(tab[a[m]], tab[b[m] - (1 << kk) + 1])
            out[ok] = res
        return out
    def eval_bounds(self, x):
        """lower and upper bounds of spline at points x >= 0 (x exact floats)."""
        t = x / self.h          # exact (h power of two)
        l = np.floor(t)
        fr = t - l              # exact (Sterbenz / l=0)
        l = l.astype(np.int64)
        beyond = l >= self.n - 1
        lc = np.clip(l, 0, self.n - 2)
        vl = self.v[lc]; vr = self.v[lc+1]
        om_lo = rd(1.0 - fr); om_hi = ru(1.0 - fr)
        om_lo = np.maximum(om_lo, 0.0)
        # values may be negative (mu); handle signs with min/max of products
        p1a = rd(vl*om_lo); p1b = rd(vl*om_hi)
        p2 = rd(vr*fr)
        lo = rd(np.minimum(p1a, p1b) + p2)
        q1a = ru(vl*om_lo); q1b = ru(vl*om_hi)
        q2 = ru(vr*fr)
        hi = ru(np.maximum(q1a, q1b) + q2)
        if self.zero_beyond:
            lo = np.where(beyond, 0.0, lo); hi = np.where(beyond, 0.0, hi)
        else:
            vlast = self.v[-1]
            lo = np.where(beyond, vlast, lo); hi = np.where(beyond, vlast, hi)
        return lo, hi
    def interval_min(self, xlo, xhi):
        lo1,_ = self.eval_bounds(xlo); lo2,_ = self.eval_bounds(xhi)
        j1 = np.floor(xlo/self.h).astype(np.int64) + 1
        j2 = np.ceil(xhi/self.h).astype(np.int64) - 1
        j1 = np.maximum(j1, 0); j2 = np.minimum(j2, self.n-1)
        inner = self.range_min(j1, j2)
        m = np.minimum(np.minimum(lo1, lo2), inner)
        if self.zero_beyond:
            # if interval extends beyond last knot, value 0 is attained
            m = np.where(xhi >= (self.n-1)*self.h, np.minimum(m, 0.0), m)
        return m
    def interval_max(self, xlo, xhi):
        _,hi1 = self.eval_bounds(xlo); _,hi2 = self.eval_bounds(xhi)
        j1 = np.floor(xlo/self.h).astype(np.int64) + 1
        j2 = np.ceil(xhi/self.h).astype(np.int64) - 1
        j1 = np.maximum(j1, 0); j2 = np.minimum(j2, self.n-1)
        inner = self.range_max(j1, j2)
        return np.maximum(np.maximum(hi1, hi2), inner)

class GSpline:
    """g(r) = r^3 W(r), W nonnegative spline: rigorous lower bound of min over [rlo, rhi], rlo>=0.
    log g is concave on each segment where W>0, so min is at interval endpoints or knots."""
    def __init__(self, W):
        self.W = W
        knots = np.arange(W.n)*W.h
        k3 = rd(rd(knots*knots)*knots)
        self.G = Spline(np.maximum(rd(k3*W.v), 0.0), W.h)   # knot lower values (only used via range_min)
    def gmin(self, rlo, rhi):
        Wlo1,_ = self.W.eval_bounds(rlo); Wlo2,_ = self.W.eval_bounds(rhi)
        Wlo1 = np.maximum(Wlo1, 0.0); Wlo2 = np.maximum(Wlo2, 0.0)
        g1 = rd(rd(rd(rd(rlo*rlo)*rlo))*Wlo1)
        g2 = rd(rd(rd(rd(rhi*rhi)*rhi))*Wlo2)
        j1 = np.floor(rlo/self.W.h).astype(np.int64) + 1
        j2 = np.ceil(rhi/self.W.h).astype(np.int64) - 1
        j1 = np.maximum(j1, 0); j2 = np.minimum(j2, self.W.n-1)
        inner = self.G.range_min(j1, j2)
        m = np.minimum(np.minimum(g1, g2), inner)
        return np.maximum(m, 0.0)

def load_cert(path):
    d = json.load(open(path))
    scale = 2.0**d['scale']
    h = d['h_num']/d['h_den']
    V = Spline(np.array(d['V'], dtype=float)/scale, h)
    Ws = [Spline(np.array(w, dtype=float)/scale, h) for w in d['W']]
    mu = Spline(np.array(d['mu'], dtype=float)/scale, d['hs_num']/d['hs_den'], zero_beyond=False)
    kap = [k[0]/k[1] for k in d['kappas']]
    return d, V, Ws, mu, kap

def box_lower(qlo, qhi, slo, shi, V, Gs, kap, mu):
    tot = V.interval_min(qlo, qhi)
    tot = np.maximum(tot, 0.0)  # V>=0 anyway
    s2lo = np.maximum(rd(slo*slo), 0.0); s2hi = ru(shi*shi)
    for G, k in zip(Gs, kap):
        k2 = k*k   # exact for dyadic kappa
        alo = np.maximum(rd(np.sqrt(np.maximum(rd(k2 + s2lo), 0.0))), 0.0); ahi = ru(np.sqrt(ru(k2 + s2hi)))
        Blo = rd(alo + k); Bhi = ru(ahi + k)
        Bplo = np.maximum(rd(alo - k), 0.0); Bphi = ru(ahi - k)
        Blo = np.maximum(Blo, 0.0)
        den1 = ru(ru(ru(qhi*Bhi)*2.0)*ahi)
        den2 = ru(ru(ru(qhi*Bphi)*2.0)*ahi)
        # term1 g(q+B)
        t1 = rd(G.gmin(rd(qlo+Blo), ru(qhi+Bhi))/den1)
        # term2 g(B-q), present iff q<B ; certain if qhi < Blo
        c2 = qhi < Blo
        r2lo = np.where(c2, rd(Blo - qhi), 0.0); r2hi = np.where(c2, ru(Bhi - qlo), 0.0)
        t2 = np.where(c2, rd(G.gmin(np.maximum(r2lo,0.0), r2hi)/den1), 0.0)
        # term3 g(q-B'), present iff q>B' ; certain if qlo > Bphi
        c3 = qlo > Bphi
        r3lo = np.where(c3, rd(qlo - Bphi), 0.0); r3hi = np.where(c3, ru(qhi - Bplo), 0.0)
        t3 = np.where(c3, rd(G.gmin(np.maximum(r3lo,0.0), r3hi)/den2), 0.0)
        tot = rd(rd(tot + t1) + rd(t2 + t3))
    mlo = mu.interval_min(slo, shi); mhi = mu.interval_max(slo, shi)
    dlo = rd(rd(qlo*qlo) - s2hi); dhi = ru(ru(qhi*qhi) - s2lo)
    p = np.minimum(np.minimum(rd(mlo*dlo), rd(mlo*dhi)), np.minimum(rd(mhi*dlo), rd(mhi*dhi)))
    out = rd(rd(tot + p) - 1.0)
    if np.isnan(out).any():
        raise RuntimeError('NaN in box lower bound')
    return out

def verify(path, delta, qbig=None, q0=1/32, s0=1/32, maxboxes=10**8, maxdepth=40, verbose=True, batch=400000):
    d, V, Ws, mu, kap = load_cert(path)
    Gs = [GSpline(W) for W in Ws]
    # far field: q >= qbig => R >= mu_min (q^2 - 1) - 1 (V,K >= 0, s<=1)
    mumin = mu.v.min()
    if qbig is None:
        assert mumin > 0
        qbig = 1.0
        while True:
            # need mumin*(qbig^2-1) - 1 >= -delta, rigorous with Fractions
            if Fraction(mumin)*(Fraction(qbig)**2-1) - 1 >= -Fraction(delta): break
            qbig += 1/32
    if verbose: print('mu_min', mumin, 'qbig', qbig, flush=True)
    nq = int(round(qbig/q0)); ns = int(round(1.0/s0))
    QL, SL = np.meshgrid(np.arange(nq)*q0, np.arange(ns)*s0, indexing='ij')
    boxes = [ (QL.ravel(), (QL+q0).ravel(), SL.ravel(), (SL+s0).ravel(), np.zeros(QL.size, dtype=np.int64)) ]
    stack = [np.stack([QL.ravel(), (QL+q0).ravel(), SL.ravel(), (SL+s0).ravel()], axis=1)]
    depth_of = [np.zeros(QL.size, dtype=np.int64)]
    inspected = 0; accepted = 0; worst = INF; maxd = 0
    t0 = time.time()
    pending = stack[0]; pdepth = depth_of[0]
    while len(pending):
        cur = pending[:batch]; cdep = pdepth[:batch]
        pending = pending[batch:]; pdepth = pdepth[batch:]
        lb = box_lower(cur[:,0], cur[:,1], cur[:,2], cur[:,3], V, Gs, kap, mu)
        inspected += len(cur)
        ok = lb >= -delta
        accepted += ok.sum()
        if ok.any(): worst = min(worst, lb[ok].min())
        bad = cur[~ok]; bdep = cdep[~ok]
        if len(bad):
            if bdep.max() >= maxdepth:
                i = np.argmin(lb[~ok])
                print('FAIL at depth limit, box', bad[i], 'lb', lb[~ok][i]); return None
            maxd = max(maxd, bdep.max()+1)
            wq = bad[:,1]-bad[:,0]; ws = bad[:,3]-bad[:,2]
            splitq = wq >= ws   # split longer side (in raw units)
            mq = (bad[:,0]+bad[:,1])/2; ms = (bad[:,2]+bad[:,3])/2
            c1 = bad.copy(); c2 = bad.copy()
            c1[splitq,1] = mq[splitq]; c2[splitq,0] = mq[splitq]
            c1[~splitq,3] = ms[~splitq]; c2[~splitq,2] = ms[~splitq]
            pending = np.concatenate([np.concatenate([c1,c2]), pending]) if len(pending) else np.concatenate([c1,c2])
            pdepth = np.concatenate([np.concatenate([bdep+1,bdep+1]), pdepth]) if len(pdepth) else np.concatenate([bdep+1,bdep+1])
        if verbose and inspected % (batch*5) < batch:
            print('  inspected %d accepted %d pending %d maxdepth %d  %.0fs'%(inspected, accepted, len(pending), maxd, time.time()-t0), flush=True)
        if inspected > maxboxes:
            print('box limit'); return None
    if verbose: print('VERIFIED: inspected %d, accepted leaves %d, max depth %d, min accepted lower bound %.3e, time %.0fs'%(inspected, accepted, maxd, worst, time.time()-t0), flush=True)
    return dict(inspected=int(inspected), accepted=int(accepted), maxdepth=int(maxd), worst=float(worst), qbig=qbig)

def exact_cost(path):
    d = json.load(open(path))
    hden = d['h_den']; hnum = d['h_num']
    assert hnum == 1
    tot = 0
    for f in [d['V']] + d['W']:
        n = len(f)
        assert f[-1] == 0
        for j in range(n-1):
            tot += (3*j+1)*f[j] + (3*j+2)*f[j+1]
    # int 2 r W = (h^2/3) sum[...]  ; values / 2^scale
    return Fraction(tot, 3*hden*hden*2**d['scale'])

if __name__ == '__main__':
    path = sys.argv[1]; delta = float(sys.argv[2])
    C = exact_cost(path)
    print('exact cost C =', C, float(C))
    r = verify(path, delta)
    if r:
        rho = 1 - Fraction(delta)
        coef = 4*rho/C
        print('coefficient 4*rho/C =', coef, float(coef))
