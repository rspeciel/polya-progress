# Adversarial search for integrated matrix area (genuine compressions). Usage: see run1.py.
import numpy as np
from scipy.optimize import minimize

def unpack(theta, N, m):
    a = theta[:N] + 1j*theta[N:2*N]
    Y = (theta[2*N:2*N+N*m] + 1j*theta[2*N+N*m:]).reshape(N, m)
    return a, Y

def grid_for(a, h, R=1.0):
    lo = np.array([a.real.min()-R, a.imag.min()-R]); hi = np.array([a.real.max()+R, a.imag.max()+R])
    xs = (np.arange(np.floor(lo[0]/h), np.ceil(hi[0]/h))+0.5)*h; ys = (np.arange(np.floor(lo[1]/h), np.ceil(hi[1]/h))+0.5)*h
    X, Yg = np.meshgrid(xs, ys); z = (X+1j*Yg).ravel()
    d = np.abs(z[:,None]-a[None,:]).min(axis=1)
    return z[d < R]

def geig(a, Y, z):
    D = np.abs(z[:,None]-a[None,:])**2           # (G,N)
    G = Y.conj().T @ Y
    L = np.linalg.cholesky(G); Li = np.linalg.inv(L)
    YL = Y @ Li.conj().T                          # orthonormal columns
    M = np.einsum('jk,gj,jl->gkl', YL.conj(), D, YL)   # (G,m,m)
    x, U = np.linalg.eigh(M)
    W = np.einsum('kl,gli->gki', Li.conj().T, U)  # generalized eigvecs w = L^{-*}u
    return D, x, W

def count(theta, N, m, h=0.004, E=1.0):
    a, Y = unpack(theta, N, m)
    z = grid_for(a, h, np.sqrt(E))
    tot = 0
    for c in np.array_split(z, max(1, len(z)//20000)):
        D = np.abs(c[:,None]-a[None,:])**2
        M = np.einsum('jk,gj,jl->gkl', Y.conj(), D - E, Y)
        tot += (np.linalg.eigvalsh(M) < 0).sum()
    return tot*h*h/(np.pi*m*E)

def smooth(theta, N, m, tau, h, E=1.0):
    a, Y = unpack(theta, N, m)
    z = grid_for(a, h, np.sqrt(E)*1.15)
    D, x, W = geig(a, Y, z)
    s = 1/(1+np.exp(-(E-x)/tau)); val = s.sum()*h*h
    ds = -(s*(1-s)/tau)*h*h                       # d val / d x_i   (G,m)
    YW = np.einsum('jk,gki->gji', Y, W)           # (G,N,m)
    # grad wrt D_j : sum_i ds_i |YW_ji|^2
    gD = np.einsum('gi,gji->gj', ds, np.abs(YW)**2)
    # dD_j/dRe a_j = 2(Re a_j - Re z), Im similarly
    ga_re = (gD*2*(a.real[None,:]-z.real[:,None])).sum(0)
    ga_im = (gD*2*(a.imag[None,:]-z.imag[:,None])).sum(0)
    # grad wrt Y: 2 Re/Im( conj(w_k) (D_j - x_i) (Yw)_j ) weighted by ds_i
    T = (D[:,:,None]-x[:,None,:])*YW               # (G,N,m_i)
    C = np.einsum('gi,gji,gki->jk', ds, T, W.conj())
    gY_re = 2*C.real; gY_im = 2*C.imag
    g = np.concatenate([ga_re, ga_im, gY_re.ravel(), gY_im.ravel()])
    return val/(np.pi*m*E), g/(np.pi*m*E)

def optimize(N, m, rng, scale=1.0, taus=(0.08,0.04,0.02,0.01), h=0.02, iters=150, theta0=None):
    if theta0 is None:
        theta = np.concatenate([rng.normal(size=2*N)*scale, rng.normal(size=2*N*m)])
    else: theta = theta0.copy()
    for tau in taus:
        f = lambda t: tuple(-v for v in smooth(t, N, m, tau, h))
        r = minimize(f, theta, jac=True, method='L-BFGS-B', options={'maxiter': iters})
        theta = r.x
    return theta

if __name__ == '__main__':
    # gradient check
    rng = np.random.default_rng(0); N, m = 5, 3
    th = np.concatenate([rng.normal(size=2*N)*0.6, rng.normal(size=2*N*m)])
    v, g = smooth(th, N, m, 0.05, 0.02)
    eps = 1e-6; num = []
    for i in [0, 3, 7, 12, 20, 33, 39]:
        e = np.zeros_like(th); e[i] = eps
        num.append(((smooth(th+e,N,m,0.05,0.02)[0]-smooth(th-e,N,m,0.05,0.02)[0])/(2*eps), g[i]))
    print(num)
