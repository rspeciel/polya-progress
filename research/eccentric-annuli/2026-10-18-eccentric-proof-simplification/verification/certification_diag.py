import numpy as np
from scipy.special import jv,yv,jn_zeros
from scipy.signal import correlate
import sys,time

def data(t):
 M=int(t+max(25,10*t**(1/3)))
 n=np.arange(M+1)
 J,Y=jv(n,t),yv(n,t)
 c=(Y-1j*J)/(Y+1j*J)
 b=(np.unwrap(np.arctan2(Y,J)[::-1])[::-1]+np.pi/2)/np.pi
 a=c-1
 return b[0]+2*b[1:].sum(),np.r_[a[:0:-1],a],int(np.floor(b+1e-11)@np.r_[1,np.full(M,2)])

def calc(j,r):
 k=2*np.sqrt(j/(1-r*r));mu=r*k
 B,a,D=data(k);BB,aa,DD=data(mu)
 corr=correlate(a,aa,method='fft').real
 L=(np.vdot(a,a).real+np.vdot(aa,aa).real)-2*corr.max()
 ell=np.argmax(corr)-(len(aa)-1)+(len(aa)-len(a))//2
 return k,mu,D-DD-j,L-3*np.pi*(B-BB-j),L,B-BB-j,ell

if __name__=='__main__':
 worst=(1e100,None); counts=0; residual=0;worstby={}
 t0=time.time()
 for j in range(3,int(sys.argv[1])+1):
  this=(1e100,None)
  for r in np.linspace(.001,j/(j+1)-1e-5,200):
   val=calc(j,r); counts+=1
   if val[2]>=0:
    residual+=1
    if val[3]<worst[0]: worst=(val[3],(j,r,val))
    if val[3]<this[0]:this=(val[3],(r,val))
  worstby[j]=this
  if j%10==0: print(j,'worst',worst,'residual',residual,'time',time.time()-t0,flush=True)
 print('worstby',worstby)
