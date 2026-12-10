from decimal import Decimal, getcontext
from fractions import Fraction
from math import ceil
from functools import lru_cache
import numpy as np
getcontext().prec=120
D=Decimal
EPS=D('1e-90')
Q=2**22
class I:
 __slots__=('lo','hi')
 def __init__(self,lo=0,hi=None):
  if isinstance(lo,I):self.lo,self.hi=lo.lo,lo.hi;return
  self.lo=D(lo);self.hi=D(lo) if hi is None else D(hi)
 def __repr__(self):return '['+str(self.lo)+','+str(self.hi)+']'
 def __add__(a,b):
  b=I(b);return I((a.lo+b.lo).next_minus(),(a.hi+b.hi).next_plus())
 __radd__=__add__
 def __neg__(a):return I(-a.hi,-a.lo)
 def __sub__(a,b):return a+-I(b)
 def __rsub__(a,b):return I(b)+-a
 def __mul__(a,b):
  b=I(b);p=[a.lo*b.lo,a.lo*b.hi,a.hi*b.lo,a.hi*b.hi]
  return I(min(p).next_minus(),max(p).next_plus())
 __rmul__=__mul__
 def __truediv__(a,b):
  b=I(b)
  if b.lo<=0<=b.hi:raise ValueError('divide zero',b)
  return a*I((1/b.hi).next_minus(),(1/b.lo).next_plus())
 def __rtruediv__(a,b):return I(b)/a
 def __pow__(a,n):
  if n<0:return 1/a**(-n)
  s=I(1)
  while n:
   if n&1:s=s*a
   a=a*a;n//=2
  return s
 def absmax(a):return max(abs(a.lo),abs(a.hi))
 def sqrt(a):
  assert a.lo>=0
  return I(a.lo.sqrt().next_minus(),a.hi.sqrt().next_plus())
 def ln(a):
  assert a.lo>0
  return I(a.lo.ln().next_minus(),a.hi.ln().next_plus())
 def widen(a,e):e=I(e).hi;return I((a.lo-e).next_minus(),(a.hi+e).next_plus())

def atan_series(x,eps=EPS):
 x=I(x);assert x.absmax()<D('.25')
 t=x;s=I(0);n=0
 while 1:
  s=s+t/(2*n+1)
  t=-t*x*x;n+=1
  err=(t.absmax()/D(2*n+1)).next_plus()
  if err<eps:return s.widen(err)

def atan(x):
 x=I(x)
 if x.hi<0:return -atan(-x)
 if x.lo<0:return I(atan(I(x.lo)).lo,atan(I(x.hi)).hi)
 factor=1
 while x.hi>=D('.2'):
  x=x/(1+(1+x*x).sqrt());factor*=2
 return factor*atan_series(x,D('1e-35'))
PI=16*atan_series(I(1)/5)-4*atan_series(I(1)/239)
def bernoulli(N):
 a=[Fraction(0)]*(N+1);b=[]
 for m in range(N+1):
  a[m]=Fraction(1,m+1)
  for j in range(m,0,-1):a[j-1]=j*(a[j-1]-a[j])
  b.append(a[0])
 return b

def gamma():
 N=256;P=30
 H=sum((I(1)/n for n in range(1,N+1)),I(0))
 out=H-I(N).ln()-I(1)/(2*N)
 B=bernoulli(2*P+2)
 for j in range(1,P+1):
  bj=B[2*j];out+=I(bj.numerator)/bj.denominator/(2*j*I(N)**(2*j))
 bj=B[2*P+2];err=(I(abs(bj.numerator))/bj.denominator/((2*P+2)*I(N)**(2*P+2))).hi
 return out.widen(err)
GAMMA=gamma()

def Jseries(t,n,weighted=False):
 z=t/2;z2=z*z
 term=z**n
 for h in range(2,n+1):term/=h
 s=I(0);ws=I(0);harm1=I(0);harm2=sum((I(1)/h for h in range(1,n+1)),I(0))
 k=0
 while 1:
  s+=term
  if weighted:ws+=term*(harm1+harm2)
  k+=1
  term=-term*z2/(k*(n+k))
  if weighted:
   harm1+=I(1)/k;harm2+=I(1)/(n+k)
  rho=(z2/((k+1)*(n+k+1))).hi
  if rho<D('.5'):
   err=(I(term.absmax())*(2*I((harm1+harm2).absmax())+I(4)/(k+1) if weighted else I(2))).hi
   if err<EPS:
    s=s.widen((I(2)*I(term.absmax())).hi)
    if weighted:ws=ws.widen(err)
    return (s,ws) if weighted else s
  if k>3000:raise RuntimeError('series runaway')

@lru_cache(maxsize=4096)
def data(tstr):
 t=I(tstr)
 if t.lo==0:return dict(B=I(0),Ar=np.array([0],dtype=np.int64),Ai=np.array([0],dtype=np.int64),eps=I(0),D=0,M=0)
 M=ceil(float(t.hi))+24+ceil(5*float(t.hi)**(1/3))
 js=[];ys=[]
 loggamma=(t/2).ln()+GAMMA
 for n in [0,1]:
  J,W=Jseries(t,n,True)
  Y=(2*loggamma*J-W)/PI
  if n==1:Y-=2/(PI*t)
  js.append(J);ys.append(Y)
 for n in range(2,M+2):
  if t.lo>=1:
   js.append(2*(n-1)*js[-1]/t-js[-2])
  else:
   js.append(Jseries(t,n))
  ys.append(2*(n-1)*ys[-1]/t-ys[-2])
 assert M>t.hi and M*(M+1)>t.hi*t.hi
 assert ys[M+1].hi<0 and ys[M].hi<0
 assert (ys[M+1]/ys[M]-M/t).lo>=0
 n0=M+1
 base=(t/2)**n0
 for n in range(2,n0+1):base/=n
 beta=base*t/(M*(-ys[M]));rho=t*t/(2*n0*(n0+1))
 Btail=2*beta/(PI*(1-rho));atail=4*beta/(1-rho)
 ar=[];ai=[];bb=[];nextb=I(0);disk=0
 for n in range(M,-1,-1):
  J,Y=js[n],ys[n]
  assert J.lo*J.hi>0 and Y.lo*Y.hi>0
  if J.absmax()>=Y.absmax():f=I('.5')+atan(Y/J)/PI
  else:
   v=J/Y
   if v.lo>0:f=1-atan(v)/PI
   elif v.hi<0:f=-atan(v)/PI
   else:raise ValueError('ratio sign')
  q=int(nextb.lo)
  b=f+q
  if n==M:
   assert q==0 and J.lo>0 and Y.hi<0
  else:
   if b.hi<=nextb.lo:q+=1;b=f+q
   if not (b.lo>nextb.hi and b.hi<nextb.lo+1):raise ValueError('phase unwrap',n,b,nextb)
  bb.append((1 if n==0 else 2)*b)
  disk+=(1 if n==0 else 2)*q
  nextb=b
  den=J*J+Y*Y
  aa=-2*J*J/den
  ab=-2*J*Y/den
  p=int(((aa.lo+aa.hi)/2*Q).to_integral_value())
  qint=int(((ab.lo+ab.hi)/2*Q).to_integral_value())
  assert aa.lo>=D(p-1)/Q and aa.hi<=D(p+1)/Q
  assert ab.lo>=D(qint-1)/Q and ab.hi<=D(qint+1)/Q
  ar.append(p);ai.append(qint)
 ar=ar[::-1];ai=ai[::-1]
 # a(-n)=a(n); fixed-point arrays have exact integer operations.
 Ar=np.array(ar[:0:-1]+ar,dtype=np.int64);Ai=np.array(ai[:0:-1]+ai,dtype=np.int64)
 N=2*M+1
 eps=atail+I(2*N)/Q
 B=sum(bb,I(0))+I(0,Btail.hi)
 return dict(B=B,Ar=Ar,Ai=Ai,eps=eps,D=disk,M=M)

def screen(k,mu,j):
 A=data(str(k));B=data(str(mu))
 # All these fixed-point operations are exact in signed int64; precheck a conservative magnitude bound.
 na=len(A['Ar']);nb=len(B['Ar']);assert (na+nb)*(4*Q)**2<2**63
 a=A['Ar'];b=A['Ai'];c=B['Ar'];d=B['Ai']
 selfa=int(a@a)+int(b@b);selfb=int(c@c)+int(d@d)
 corr=np.correlate(a,c,'full')+np.correlate(b,d,'full')
 maxcorr=max(0,int(corr.max()))
 L=I(selfa+selfb-2*maxcorr)/(Q*Q)-5*(A['eps']+B['eps'])
 margin=L-3*PI*(A['B']-B['B']-j)
 return dict(margin=margin,L=L,excess=A['B']-B['B']-j,disk=A['D']-B['D']-j,M=(A['M'],B['M']),tails=(A['eps'],B['eps']))

if __name__=='__main__':
 import time
 t0=time.time()
 print('pi',PI,'gamma',GAMMA)
 for t in ['1','2','4.2','10','20','50']:
  a=data(t);print(t,'B',a['B'],'D',a['D'],'M',a['M'],'eps',a['eps'],'time',time.time()-t0,flush=True)
 j=3;r=I('0.565');k=(4*j/(1-r*r)).sqrt().hi;mu=(r*k).hi
 print('screen',screen(k,mu,j),'time',time.time()-t0)
