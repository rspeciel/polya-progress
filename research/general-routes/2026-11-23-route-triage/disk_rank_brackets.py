# Cut-and-reflect bracket on the unit-area disk: even spectrum of each reflected half.
# lambda_k(Omega) >= k-th eigenvalue of the direct sum of the two even spectra.
import numpy as np
from scipy.special import jn_zeros
ev=[]
for n in range(0,12):
    for j in jn_zeros(n,6): ev.append(np.pi*j*j)   # one even mode per (n,k) about a diameter
ev=np.sort(ev); both=np.sort(np.concatenate([ev,ev]))
for k in [3,4,5,6]:
    print(f"k={k}: bracket {both[k-1]:.3f}  target 4 pi k = {4*np.pi*k:.3f}  pass={both[k-1]>4*np.pi*k}")
