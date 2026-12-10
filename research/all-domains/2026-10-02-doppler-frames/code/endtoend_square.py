"""
End-to-end numerical consistency check of the scalar reduction on the square (0,pi)^2.
Computes the radial profiles f_j of actual Dirichlet eigenfunctions at a cut E, then checks
 (a) moments  int 2q f_j = 1/Q,  int 2q^3 f_j = s_j^2/Q,
 (b) ordinary cap sum_j f_j <= 1,
 (c) Doppler caps  sum_{j,sig} r^2 f_j(|r-beta|)/(s_j^2+beta^2) <= 1,
 (d) the certificate integral  sum_j int 2q f_j (V + sum K)(q,s_j) <= C,  and >= rho m/Q.
"""
import numpy as np, json, sys
from verify import load_cert, exact_cost

def F1(m, t):
    t = np.asarray(t, dtype=complex)
    num = m*(1 - (-1)**m*np.exp(-1j*np.pi*t)); den = m*m - t*t
    safe = np.abs(den) > 1e-9
    return np.where(safe, num/np.where(safe, den, 1), (-0.5j*np.pi)*np.sign(t.real))

def uhat2(m, n, X, Y):
    return np.abs((1/(2*np.pi))*(2/np.pi)*F1(m, X)*F1(n, Y))**2

E = float(sys.argv[2]) if len(sys.argv) > 2 else 40.0
A = np.pi**2; M = A/(4*np.pi**2); Q = A*E/(4*np.pi)
modes = [(m,n) for m in range(1,40) for n in range(1,40) if m*m+n*n <= E]
s = np.array([np.sqrt((m*m+n*n)/E) for (m,n) in modes])
print('E', E, 'm =', len(modes), 'Q =', Q, 'm/Q =', len(modes)/Q)
qg = np.linspace(0, 6, 1201)          # normalized radius grid
al = np.linspace(0, 2*np.pi, 721)[:-1]
f = np.zeros((len(modes), len(qg)))
for i,(m,n) in enumerate(modes):
    X = np.sqrt(E)*qg[:,None]*np.cos(al)[None,:]; Y = np.sqrt(E)*qg[:,None]*np.sin(al)[None,:]
    f[i] = uhat2(m, n, X, Y).mean(axis=1)/M
dq = qg[1]-qg[0]
m1 = (2*qg*f).sum(1)*dq; m3 = (2*qg**3*f).sum(1)*dq
print('(a) moment errors (truncated at q=6):', np.abs(m1*Q-1).max(), np.abs(m3*Q - s**2).max())
print('(b) max sum f_j:', f.sum(0).max())
fi = lambda i, x: np.interp(x, qg, f[i], right=0.0)
worst = 0
for kap in np.linspace(-3, 3, 61):
    r = np.linspace(0, 4, 801)
    tot = np.zeros_like(r)
    for i in range(len(modes)):
        a = np.sqrt(kap*kap + s[i]**2)
        for b in (kap+a, kap-a):
            tot += r*r*fi(i, np.abs(r-b))/(s[i]**2 + b*b)
    worst = max(worst, tot.max())
print('(c) max Doppler cap:', worst)
# (d) certificate integral
if len(sys.argv) > 1:
    d, V, Ws, mu, kap = load_cert(sys.argv[1])
    C = float(exact_cost(sys.argv[1]))
    from dop import DopplerDual
    from fasteval import FastR
    qk = np.arange(V.n)*V.h; sk = np.arange(mu.n)*mu.h
    D = DopplerDual(kap, qk, sk)
    x = np.concatenate([V.v] + [W.v for W in Ws] + [mu.v])
    Fr = FastR(D, x)
    tot = 0.0; low = 0.0
    qq = qg[1:]
    for i in range(len(modes)):
        L = Fr(qq, np.full(len(qq), s[i])) + 1.0          # V + sum K + mu (q^2-s^2)
        mu_s = np.interp(s[i], sk, mu.v)
        Lpos = L - mu_s*(qq**2 - s[i]**2)                 # V + sum K
        tot += (2*qq*f[i,1:]*Lpos).sum()*dq
    print('(d) sum_j int 2q f_j (V+sum K) =', tot, ' <= C =', C, ';  rho*m/Q =', len(modes)/Q)
