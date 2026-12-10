# Inspect a saved optimum: python3 insp.py file.npy N m
import numpy as np, sys
from ma import *
f=sys.argv[1]; N=int(sys.argv[2]); m=int(sys.argv[3])
th=np.load(f); a,Y=unpack(th,N,m)
G=Y.conj().T@Y; L=np.linalg.cholesky(G); X=Y@np.linalg.inv(L).conj().T
w=np.sum(np.abs(X)**2,axis=1)   # tr W_j
print('sites',np.round(a,3)); print('trW',np.round(w,4))
P=X@X.conj().T; print('diag P',np.round(np.diag(P).real,4))
# pairwise distances
print('dists',np.round(np.abs(a[:,None]-a[None,:]),3))
for h in [0.004,0.002]: print(h,count(th,N,m,h=h))
