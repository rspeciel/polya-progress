# One-level extraction: the best eigenvalue bound lambda_k >= c * 4 pi k/|Omega| that a single
# sharp rung implies on its own (worst case: lambda_1=...=lambda_k).
#  gamma shape s:  c = max_x x*Q(s-1,x)/(s-1)      (Q = regularized upper incomplete gamma)
#  power sums p:   c = (p+1)^(-1/p)
#  Riesz order g:  c = (g/(1+g))^g
import numpy as np
from scipy.special import gammaincc
from scipy.optimize import brentq, minimize_scalar
rec=6596868440064/2150618428331/4   # current unrestricted constant, as a fraction of 4 pi
def c_gamma(s):
    f=lambda x: -x*gammaincc(s-1,x)/(s-1)
    r=minimize_scalar(f,bounds=(1e-9,s+20*np.sqrt(s)),method='bounded',options={'xatol':1e-12})
    return -r.fun
c_pow=lambda p:(p+1)**(-1/p)
c_riesz=lambda g:(g/(1+g))**g
print("current record fraction:",rec)
for s in [2,19/7,3,5,10,30,67,100]: print(f"gamma s={s:7.3f}: c={c_gamma(s):.4f}")
s_rec=brentq(lambda s:c_gamma(s)-rec,10,200); print("gamma shape to beat record:",s_rec)
print("power p to beat record:",brentq(lambda p:c_pow(p)-rec,1.01,100)," p for 0.99:",brentq(lambda p:c_pow(p)-0.99,1.01,1e5))
print("Riesz order to beat record:",brentq(lambda g:c_riesz(g)-rec,1e-6,1)," order for 0.99:",brentq(lambda g:c_riesz(g)-0.99,1e-9,0.5))
