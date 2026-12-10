# Disk test of a weighted "shadow principle":
#   high_w(q) >= kappa * low_w(q),  weights W_j(q) = ((s_j^2 - q^2)/(s_j^2 + nu))^2,
# where low = eigenfunctions with s_j <= 1 (lambda_j <= E), high = the rest, f_j = normalized radial Fourier profile.
import numpy as np
from scipy.special import jv, jn_zeros
NMAX, KMAX = 150, 60
modes=[]
for n in range(NMAX+1):
    z = jn_zeros(n, KMAX)
    for j in z: modes.append((n, j, 1 if n==0 else 2))
modes = np.array(modes)
nn, jj, mult = modes[:,0].astype(int), modes[:,1], modes[:,2]
def profiles(X, q):
    # f_j(q) in LP units for the unit disk at energy E = X^2 (one row per mode, multiplicity included)
    Xq = X*q[None,:]
    J = jv(nn[:,None], Xq)
    den = (Xq**2 - jj[:,None]**2)
    with np.errstate(divide='ignore', invalid='ignore'):
        f = 4*jj[:,None]**2*J**2/den**2
    # removable singularity at Xq = j
    bad = np.abs(den) < 1e-9
    if bad.any():
        jp = 0.5*(jv(nn-1, jj) - jv(nn+1, jj))
        f[bad] = (jp[:,None]**2*np.ones_like(f))[bad]  # limit: 4 j^2 (J_n'(j) j eps)^2/(2 j j eps)^2 = J_n'(j)^2
    return f*mult[:,None]
q = np.linspace(0, 2.0, 101)
# completeness check at a few X
for X in []:
    f = profiles(X, q)
    keep = jj < 300
    print('X=%g completeness: min %.4f max %.4f (truncated at j<300)'%(X, f[keep].sum(0)[:200].min(), f[keep].sum(0)[:200].max()))
if __name__=="__main__":
 for nu in [0.25, 1.0]:
     worst = (9, None)
     for X in np.concatenate([jn_zeros(0,3), jn_zeros(1,3), np.linspace(2.5, 40, 76)]):
         f = profiles(X, q); s = jj/X
         W = ((s[:,None]**2 - q[None,:]**2)/(s[:,None]**2 + nu))**2
         low = s <= 1 + 1e-12
         lw = (f[low]*W[low]).sum(0); hw = (f[~low]*W[~low]).sum(0)
         ok = lw > 1e-6
         if ok.any():
             r = hw[ok]/lw[ok]; i = np.argmin(r)
             if r[i] < worst[0]: worst = (r[i], (X, q[ok][i], lw[ok][i], hw[ok][i]))
     print('nu=%g  min high_w/low_w over disks = %.4f at (X, q, low_w, high_w) = %s'%(nu, worst[0], np.round(worst[1],4)), flush=True)
