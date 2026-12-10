# Discrete analogue check: Dirichlet graph Laplacian on the plus pentomino vs |S| * IDS of Z^2
import numpy as np, math
from scipy.integrate import quad
def ids(E):  # |{theta in [-pi,pi]^2 : 4-2cos t1-2cos t2 < E}|/(4 pi^2)
    return quad(lambda t: 2*np.arccos(np.clip(2-E/2-np.cos(t),-1,1)),-np.pi,np.pi,limit=400)[0]/(4*math.pi**2)
A=np.zeros((5,5)); A[0,1:]=A[1:,0]=1
ev=np.sort(4-np.linalg.eigvalsh(A)); print("plus pentomino Dirichlet eigenvalues:",np.round(ev,12))
for E in [2.0,2.02,2.05]:
    print("E=%.2f: count(<=E)=%d, 5*IDS(E)=%.5f, continuum Weyl 5E/(4pi)=%.5f"%(E,(ev<=E+1e-12).sum(),5*ids(E),5*E/(4*math.pi)))
