# Codimension-one inverse form search: python3 codim1.py N restarts seed  -> min lost area / pi.
import numpy as np, sys, time
from scipy.optimize import minimize
# lost area L = Area{ z : sum_j w_j/(|z-a_j|^2-1) < 0 },  conjecture (codim-1 matrix area): L >= pi
def grid(a, h, R):
    lo = np.array([a.real.min()-R, a.imag.min()-R]); hi = np.array([a.real.max()+R, a.imag.max()+R])
    xs = (np.arange(np.floor(lo[0]/h), np.ceil(hi[0]/h))+0.5)*h; ys = (np.arange(np.floor(lo[1]/h), np.ceil(hi[1]/h))+0.5)*h
    X, Yg = np.meshgrid(xs, ys); z = (X+1j*Yg).ravel()
    d = np.abs(z[:,None]-a[None,:]).min(axis=1); return z[d < R]
def unpack(th, N):
    a = th[:N]+1j*th[N:2*N]; s = th[2*N:]; w = np.exp(s); w = w/w.sum(); return a, w
def exact(th, N, h=0.002):
    a, w = unpack(th, N); z = grid(a, h, 1.0); tot = 0
    for c in np.array_split(z, max(1, len(z)//200000)):
        f = ((w[None,:])/(np.abs(c[:,None]-a[None,:])**2-1)).sum(1); tot += (f < 0).sum()
    return tot*h*h/np.pi
def smooth(th, N, tau, h):
    a, w = unpack(th, N); z = grid(a, h, 1.0)
    dz = z[:,None]-a[None,:]; q = np.abs(dz)**2-1; inv = 1/q
    f = (w[None,:]*inv).sum(1); u = np.arctan(f)
    s = 1/(1+np.exp(np.clip(u/tau, -50, 50)))      # indicator of f<0
    val = s.sum()*h*h/np.pi
    ds_df = -(s*(1-s)/tau)/(1+f*f)*h*h/np.pi       # (G,)
    # df/da_j: w_j * (-1/q^2) * dq/da ; dq/dRe a = -2 Re dz, dq/dIm a = -2 Im dz
    c = ds_df[:,None]*w[None,:]*(-inv**2)
    ga_re = (c*(-2*dz.real)).sum(0); ga_im = (c*(-2*dz.imag)).sum(0)
    gw = (ds_df[:,None]*inv).sum(0)                 # d/dw_j
    gs = w*(gw - (gw*w).sum())                      # softmax chain
    return val, np.concatenate([ga_re, ga_im, gs])
def opt(N, rng, sc):
    th = np.concatenate([rng.normal(size=2*N)*sc, rng.normal(size=N)*0.5])
    for tau in (0.2, 0.1, 0.05, 0.025):
        r = minimize(lambda t: smooth(t, N, tau, 0.02), th, jac=True, method='L-BFGS-B', options={'maxiter':200}); th = r.x
    return th
if __name__ == '__main__':
    N = int(sys.argv[1]); R = int(sys.argv[2]); rng = np.random.default_rng(int(sys.argv[3])); res=[]
    for r in range(R):
        sc = rng.choice([0.3,0.6,1.0,1.5,2.0]); th = opt(N, rng, sc); L = exact(th, N, 0.004)
        a, w = unpack(th, N); res.append((L, r)); np.save(f'c1_N{N}_r{r}_s{sys.argv[3]}.npy', th)
        print(f'N={N} r={r} sc={sc} L/pi={L:.5f} minw={w.min():.3g} diam={np.abs(a[:,None]-a[None,:]).max():.3f}', flush=True)
    res.sort(); print('LOWEST', res[:4])
