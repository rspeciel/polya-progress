"""
Sanity check of the Doppler Bessel inequality on the square (0,pi)^2:
  sum_{j,+-} |xi|^2 |u_j^(xi - b_j^{+-} theta)|^2 / (lambda_j + b^2) <= M = |Omega|/(4 pi^2) = 1/4,
  b_j^{+-} = kappa +- sqrt(kappa^2 + lambda_j).
Eigenfunctions u_{mn} = (2/pi) sin(m x) sin(n y), lambda = m^2+n^2.
Unitary FT: u^(xi) = (1/2pi) int e^{-i x.xi} u dx.
"""
import numpy as np

def F1(m, t):
    # int_0^pi sin(m x) e^{-i x t} dx = m (1 - (-1)^m e^{-i pi t}) / (m^2 - t^2)
    t = np.asarray(t, dtype=complex)
    num = m*(1 - (-1)**m*np.exp(-1j*np.pi*t))
    den = m*m - t*t
    safe = np.abs(den) > 1e-9
    out = np.where(safe, num/np.where(safe, den, 1), (-0.5j*np.pi)*np.sign(t.real))
    return out

def uhat(m, n, xi):
    # xi: (...,2)
    return (1/(2*np.pi))*(2/np.pi)*F1(m, xi[...,0])*F1(n, xi[...,1])

def doppler_lhs(Lmax, xi, theta, kappa):
    tot = 0.0
    M = 1/4
    for m in range(1, int(np.sqrt(Lmax))+1):
        for n in range(1, int(np.sqrt(Lmax))+1):
            lam = m*m+n*n
            if lam > Lmax: continue
            a = np.sqrt(kappa*kappa+lam)
            for b in (kappa+a, kappa-a):
                pt = xi - b*theta
                tot += np.dot(xi,xi)*abs(uhat(m,n,pt))**2/(lam+b*b)
    return tot/M

rng = np.random.default_rng(0)
worst = 0
for trial in range(300):
    E = rng.uniform(2, 60)
    xi = rng.normal(size=2)*rng.uniform(0.2, 2.0)*np.sqrt(E)
    ang = rng.uniform(0, 2*np.pi); theta = np.array([np.cos(ang), np.sin(ang)])
    kappa = rng.normal()*np.sqrt(E)
    v = doppler_lhs(E, xi, theta, kappa)
    worst = max(worst, v)
print('max normalized LHS over random trials (cut at E):', worst)
# full-sum check with large cutoff: should be <= 1 and roughly kappa-independent
xi = np.array([2.3, 1.1]); theta = np.array([1.0, 0.0])
for kappa in [0.0, 1.0, -2.0, 4.0]:
    print('kappa', kappa, 'cut 400:', doppler_lhs(400, xi, theta, kappa), 'cut 1600:', doppler_lhs(1600, xi, theta, kappa))
