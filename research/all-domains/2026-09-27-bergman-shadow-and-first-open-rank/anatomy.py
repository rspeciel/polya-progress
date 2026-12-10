import numpy as np, math
from bergman_rect import rect_bergman, rect_modes
from disk_spectrum import disk_modes
def rect_data(a,b,K):
    md=rect_modes(a,b,4*np.pi*K/(a*b)*1.6+200)[:K+10]
    lam=np.array([l for l,m,n in md]); p=rect_bergman(a,b,90,240,[(m,n) for l,m,n in md])
    return lam, 4*p/lam, a*b, 2*(a+b)
def disk_data(K):
    lam=[];h=[]
    for n,s,j in disk_modes(4.0*K*1.3):
        if n==0: lam.append(j*j);h.append(16/j**4)
        else: lam+=[j*j]*2; h+=[8*(n+1)/j**4]*2
    lam=np.array(lam);h=np.array(h);o=np.argsort(lam,kind='stable')
    return lam[o],h[o],math.pi,2*math.pi
def anatomy(lam,h,A,P,K,label):
    cs=np.cumsum(h); csl=np.cumsum(lam)
    rows=[]
    for k in range(1,K+1):
        if abs(lam[k]-lam[k-1])<1e-9*lam[k-1]: continue
        L=lam[k-1]; lb=csl[k-1]/k; sq=math.sqrt(L)
        MP=A/math.pi-4*k/L; S=A/math.pi-cs[k-1]; cutsh=cs[k-1]-4*k/L; RHS=2*k*(1/L-1/(4*lb-L))
        rows.append((k,sq*MP/P,sq*S/P,sq*cutsh/P,sq*RHS/P,S/RHS if RHS>0 else np.inf))
    R=np.array(rows)
    hi=R[R[:,0]>K/2]
    print(f"{label}: k in ({K//2},{K}], per unit perimeter x sqrt(lambda_k):")
    print("   Polya margin  mean %.3f [%.3f,%.3f]"%(hi[:,1].mean(),hi[:,1].min(),hi[:,1].max()))
    print("   tail S_k      mean %.3f [%.3f,%.3f]"%(hi[:,2].mean(),hi[:,2].min(),hi[:,2].max()))
    print("   cut-4k/L      mean %.3f [%.3f,%.3f]  negative in %d of %d non-split k"%(hi[:,3].mean(),hi[:,3].min(),hi[:,3].max(),(hi[:,3]<0).sum(),len(hi)))
    print("   RHS(C_B)      mean %.3f [%.3f,%.3f]"%(hi[:,4].mean(),hi[:,4].min(),hi[:,4].max()))
    print("   min S_k/RHS over all k<=K: %.3f ; fraction k<=K with cut<4k/L: %.2f"%(R[:,5].min(), (R[:,3]<0).mean()))
    return R
anatomy(*disk_data(4000),4000,"unit disk")
for a,b in [(1,1),(1,math.sqrt(2)),(1,2)]:
    lam,h,A,P=rect_data(a,b,400); anatomy(lam,h,A,P,400,f"rectangle {a}x{b:.4f}")
