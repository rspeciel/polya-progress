import numpy as np
from bergman_rect import rect_bergman, rect_modes
def check(a,b,K,N=90,M=240):
    A=a*b
    md=rect_modes(a,b,4*np.pi*K/A*1.6+200)[:K+5]
    lam=np.array([l for l,m,n in md]); p=rect_bergman(a,b,N,M,[(m,n) for l,m,n in md])
    h=4*p/lam; cs=np.cumsum(h); csl=np.cumsum(lam)
    worst=(9,None); out=[]
    for k in range(1,K+1):
        L=lam[k-1]; lb=csl[k-1]/k
        S=A/np.pi-cs[k-1]; RHS=2*k*(1/L-1/(4*lb-L))
        lhs=2*k*(1/L+1/(4*lb-L))+S
        r=lhs/(4*k/L); tP=A*L/(4*np.pi*k)
        out.append((k,r,tP,S,RHS))
        if r<worst[0]: worst=(r,(k,tP,S,RHS))
    return worst,out
for (a,b) in [(1,1),(1,2),(1,3),(1,5),(1,np.sqrt(2)),(1,10)]:
    K=300 if b<6 else 200
    w,out=check(a,b,K)
    print("rect %g x %g: worst C_B ratio %.5f at k=%d (Polya t=%.4f, S_k=%.5f, RHS=%.5f)"%(a,b,w[0],w[1][0],w[1][1],w[1][2],w[1][3]),flush=True)
