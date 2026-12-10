# p_j = ||P_B u_j||^2 for rectangle eigenfunctions via Arnoldi-orthonormalized holomorphic polynomials.
import numpy as np, sys
from numpy.polynomial.legendre import leggauss
def rect_bergman(a,b,N,M,modes):
    xg,wg=leggauss(M)
    x=(xg+1)*a/2; wx=wg*a/2
    y=(xg+1)*b/2; wy=wg*b/2
    X,Y=np.meshgrid(x,y,indexing='ij'); W=np.outer(wx,wy).ravel()
    z=(X+1j*Y).ravel()-(a+1j*b)/2
    sw=np.sqrt(W)
    Q=np.zeros((len(z),N+1),dtype=complex)
    q=np.ones(len(z),dtype=complex)*sw; q/=np.linalg.norm(q); Q[:,0]=q
    for k in range(1,N+1):
        v=z*Q[:,k-1]
        for it in range(2):
            v-=Q[:,:k]@(Q[:,:k].conj().T@v)
        Q[:,k]=v/np.linalg.norm(v)
    # eigenfunctions weighted by sqrt(W)
    ps=[]
    for (m,n) in modes:
        u=(2/np.sqrt(a*b))*np.sin(m*np.pi*X/a)*np.sin(n*np.pi*Y/b)
        uw=u.ravel()*sw
        c=Q.conj().T@uw
        ps.append(np.sum(np.abs(c)**2))
    return np.array(ps)
def rect_modes(a,b,lmax):
    out=[]
    for m in range(1,200):
        for n in range(1,200):
            l=np.pi**2*(m*m/a**2+n*n/b**2)
            if l<=lmax: out.append((l,m,n))
    out.sort()
    return out
if __name__=="__main__":
    a,b=float(sys.argv[1]),float(sys.argv[2]); K=int(sys.argv[3])
    A=a*b
    md=rect_modes(a,b,4*np.pi*K/A*1.6+50)[:K]
    for N,M in [(60,160),(100,220),(140,260)]:
        p=rect_bergman(a,b,N,M,[(m,n) for l,m,n in md])
        lam=np.array([l for l,m,n in md])
        h=4*p/lam
        print("N=%d  p[:6]="%N, np.round(p[:6],6), " sum_{j<=K} h=%.6f  A/pi=%.6f"%(h.sum(),A/np.pi),flush=True)
