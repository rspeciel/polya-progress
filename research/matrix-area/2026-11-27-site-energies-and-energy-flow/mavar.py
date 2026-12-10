# Site-energy (SE) search: python3 mavar.py m N restarts seed. Uses QR orthonormalization (see run file, false positive).
# Test the site-dependent-energy strengthening (MA-var):
#   int n_-( Y^* diag(|z-a_j|^2 - e_j) Y ) dA  <=  pi * sum_j (e_j)_+ * (P)_{jj}
import numpy as np, sys
from scipy.optimize import minimize
def grid(a, rad, h):
    lo = np.array([(a.real-rad).min(), (a.imag-rad).min()]); hi = np.array([(a.real+rad).max(), (a.imag+rad).max()])
    xs = (np.arange(np.floor(lo[0]/h), np.ceil(hi[0]/h))+0.5)*h; ys = (np.arange(np.floor(lo[1]/h), np.ceil(hi[1]/h))+0.5)*h
    X, Yg = np.meshgrid(xs, ys); z = (X+1j*Yg).ravel()
    ok = (np.abs(z[:,None]-a[None,:]) < rad[None,:]).any(1); return z[ok]
def unpack(th, N, m):
    a = 1.5*np.tanh(th[:N])+1.5j*np.tanh(th[N:2*N]); e = 0.15+1.35/(1+np.exp(-th[2*N:3*N])); Y = (th[3*N:3*N+N*m]+1j*th[3*N+N*m:]).reshape(N,m); return a, e, Y
def ratio_exact(th, N, m, h=0.004):
    a, e, Y = unpack(th, N, m); X = np.linalg.qr(Y)[0]
    p = np.sum(np.abs(X)**2, 1); rhs = np.pi*np.sum(e*p)
    z = grid(a, np.sqrt(e), h); tot = 0
    for c in np.array_split(z, max(1, len(z)//20000)):
        D = np.abs(c[:,None]-a[None,:])**2 - e[None,:]
        M = np.einsum('jk,gj,jl->gkl', X.conj(), D, X); tot += (np.linalg.eigvalsh(M) < 0).sum()
    return tot*h*h/rhs
def smooth(th, N, m, tau, h):
    a, e, Y = unpack(th, N, m); X = np.linalg.qr(Y)[0]
    p = np.sum(np.abs(X)**2, 1); rhs = np.pi*np.sum(e*p)
    z = grid(a, np.sqrt(e)*1.1, h)
    D = np.abs(z[:,None]-a[None,:])**2 - e[None,:]
    M = np.einsum('jk,gj,jl->gkl', X.conj(), D, X); x = np.linalg.eigvalsh(M)
    s = 1/(1+np.exp(np.clip(x/tau, -60, 60))); return s.sum()*h*h/rhs
def opt(N, m, rng):
    th = np.concatenate([rng.normal(size=2*N)*rng.choice([0.3,0.7,1.2]), rng.normal(size=N)*0.7, rng.normal(size=2*N*m)])
    for tau in (0.08, 0.04, 0.02):
        r = minimize(lambda t: -smooth(t, N, m, tau, 0.03), th, method='Powell', options={'maxfev': 1500, 'xtol':1e-3, 'ftol':1e-5}); th = r.x
    return th
if __name__ == '__main__':
    m = int(sys.argv[1]); N = int(sys.argv[2]); R = int(sys.argv[3]); rng = np.random.default_rng(int(sys.argv[4]))
    out = []
    for r in range(R):
        th = opt(N, m, rng); q = ratio_exact(th, N, m); out.append(q)
        a, e, Y = unpack(th, N, m); print(f'm={m} N={N} r={r} ratio={q:.5f} e={np.round(e,3)}', flush=True)
        np.save(f'mv_m{m}_N{N}_r{r}_s{sys.argv[4]}.npy', th)
    print('MAX', max(out))
