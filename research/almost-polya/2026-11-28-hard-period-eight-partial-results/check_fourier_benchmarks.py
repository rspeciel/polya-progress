from fractions import Fraction as F
from math import factorial, lcm

pi0=F('3.14159265358979323846264338327950288419716939937510')
pi1=pi0+F(1,10**50)
def atan_bounds(q):
    s=sum(F((-1)**j,(2*j+1)*q**(2*j+1)) for j in range(80))
    return s,s+F(1,161*q**161)
u,v=atan_bounds(5); r,s=atan_bounds(239)
assert pi0<16*u-4*s<16*v-4*r<pi1
assert F('3.141592653589793')<pi0<pi1<F('3.141592653589794')
I=lambda x:(F(x),F(x))
def add(a,b): return a[0]+b[0],a[1]+b[1]
def mul(a,b):
    v=[x*y for x in a for y in b]
    return min(v),max(v)
def series(u,kind,N):
    def coeff(j):
        if kind=='J1':
            return F((-1)**j,4**j*factorial(j)*factorial(j+1))
        return F((-1)**j,factorial(2*j+(kind=='sin')))
    v=I(0)
    for j in range(N-1,-1,-1):
        v=add(I(coeff(j)),mul(u,v))
    rem=abs(coeff(N))*u[1]**N
    assert abs(coeff(N+1))*u[1]<abs(coeff(N))
    return add(v,(-rem,rem))
Q0=10**16; QB=10**12
def outward(a):
    return F(a[0]*Q0//1,Q0),F(-((-a[1]*Q0)//1),Q0)
def trig_pi(r,kind):
    return outward(series((pi0*pi0*r*r,pi1*pi1*r*r),kind,22))
def rounded(v):
    m=(QB*(v[0]+v[1])/2)//1
    assert F(m-1,QB)<=v[0]<=v[1]<=F(m+1,QB)
    return m

def pixel_moments():
    cos=[trig_pi(F(j,24),'cos') for j in range(25)]
    sinc=[trig_pi(F(j,48),'sin') for j in range(5)]
    w=(24,24,24,24,17,15,13,12,10,9,8,7,7,6,5,5,
       4,4,3,3,3,3,3,3,3)
    def fold(j):
        j=j%48
        return min(j,48-j)
    K=[]
    for i in range(48):
        for j in range(48):
            d,h=fold(i),fold(j)
            if h<=w[d] or (d>=21 and h>=21 and (d,h)!=(21,21)):
                K.append((i,j))
    assert len(K)==988
    moment={}
    for r in range(5):
        for s in range(5):
            v=I(0)
            for i,j in K:
                v=add(v,mul(cos[fold(r*i)],cos[fold(s*j)]))
            v=mul(mul(mul(v,sinc[r]),sinc[s]),I(F(1,48**2)))
            moment[r,s]=rounded(v)
    return moment

def disk_moments():
    a=F(117,200); moment={}
    for r in range(5):
        for s in range(5):
            if r==s==0:
                v=I(1-a)
            else:
                u=mul(I(4*a*(r*r+s*s)),(pi0,pi1))
                v=mul(I(-a),series(u,'J1',60))
            moment[r,s]=rounded(v)
    return moment

def inverse(A):
    n=len(A)
    R=[row[:]+[F(i==j) for j in range(n)]
       for i,row in enumerate(A)]
    for i in range(n):
        assert R[i][i]>0
        R[i]=[v/R[i][i] for v in R[i]]
        for j in range(n):
            if j!=i:
                t=R[j][i]
                R[j]=[u-t*v for u,v in zip(R[j],R[i])]
    return [row[n:] for row in R]

def inertia(A):
    A=[row[:] for row in A]; prev=1; neg=0; n=len(A)
    for i in range(n):
        p=A[i][i]; assert p!=0
        neg+=(p*prev<0)
        for j in range(i+1,n):
            for k in range(j,n):
                q,r=divmod(p*A[j][k]-A[j][i]*A[i][k],prev)
                assert r==0
                A[j][k]=A[k][j]=q
        prev=p
    return neg

def check(moment):
    ns=[(i,j) for i in range(-2,3) for j in range(-2,3)]
    n=len(ns)
    B=[[F(moment[abs(i-k),abs(j-l)]-n*(r==s),QB)
        for s,(k,l) in enumerate(ns)]
       for r,(i,j) in enumerate(ns)]
    S=[[F(r==s)-B[r][s] for s in range(n)] for r in range(n)]
    R=inverse(S); Q=10**8
    C=[[(Q*(R[i][j]-F(i==j)))//1-n*(i==j)
        for j in range(n)] for i in range(n)]
    assert all(C[i][j]==C[j][i] for i in range(n) for j in range(n))
    assert inertia(C)==0
    E0=F(1621,1000); L=F(25,4); s=F(1,10)
    mu=(L-E0)/4; nu=F(3,4)*(1-E0/L)
    h2=F(2,1600)
    assert s>h2 and (s-h2)**2>4*E0*h2
    assert E0*pi0*pi0>16*F(9999,10000)
    for i in range(10):
        for j in range(10):
            p=[(F(k)+F(2*i+1,40),F(l)+F(2*j+1,40)) for k,l in ns]
            A=[]
            for r in range(n):
                row=[]
                for t in range(n):
                    diag=sum(v*v for v in p[r])-E0-s if r==t else 0
                    dot=sum(v*w for v,w in zip(p[r],p[t]))
                    row.append(diag+(mu-s*nu+nu*dot)*F(C[r][t],Q))
                A.append(row)
            D=lcm(*(v.denominator for row in A for v in row))
            assert inertia([[int(D*v) for v in row] for row in A])==1

check(pixel_moments()); print('pixel checks passed')
check(disk_moments()); print('disk checks passed')
