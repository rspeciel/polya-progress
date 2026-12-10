import numpy as np
from scipy.special import jn_zeros
def disk_modes(lam_max):
    """Unit disk Dirichlet modes (n,s,j) with j^2<=lam_max, real basis multiplicity."""
    out=[]
    n=0
    while True:
        # number of zeros below sqrt(lam_max): estimate
        m=int(np.sqrt(lam_max)/np.pi+n/2+5)
        z=jn_zeros(n,m)
        z=z[z**2<=lam_max]
        if len(z)==0: break
        for s,j in enumerate(z,1):
            out.append((n,s,j))
        n+=1
    return out
