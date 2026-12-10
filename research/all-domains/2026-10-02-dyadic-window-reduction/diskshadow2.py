# q-dependent version: kappa(q) = min over disks (all X) of high_w/low_w at frequency q.
import numpy as np
from scipy.special import jn_zeros
import diskshadow as D
q = np.linspace(0, 2.0, 41)
for nu in [0.25, 1.0]:
    best = np.full(len(q), np.inf)
    for X in np.concatenate([jn_zeros(0,4), jn_zeros(1,4), jn_zeros(2,3), np.linspace(2.45, 40, 151)]):
        f = D.profiles(X, q); s = D.jj/X
        W = ((s[:,None]**2 - q[None,:]**2)/(s[:,None]**2 + nu))**2
        low = s <= 1 + 1e-12
        lw = (f[low]*W[low]).sum(0); hw = (f[~low]*W[~low]).sum(0)
        r = np.where(lw > 1e-7, hw/np.maximum(lw,1e-300), np.inf)
        best = np.minimum(best, r)
    print('nu', nu, 'kappa(q):', ' '.join('%.2f:%.3f'%(a,b) for a,b in zip(q[::2], best[::2])), flush=True)
    np.save('kappa_nu%g.npy'%nu, np.vstack([q, best]))
