"""Exploratory coherent, area-preserving ellipse clusters by source collocation.
No Rayleigh-Ritz or certified scattering bounds are claimed. The positive-
imaginary-frequency relative determinant fixes the interaction winding.
"""
import argparse,json
from pathlib import Path
import numpy as np
from scipy.special import hankel1,hankel1e,jv
from scipy.linalg import solve
from threadpoolctl import threadpool_limits
from asymmetric_clusters import single_loss

class EllipseRing:
 def __init__(self,t,nodes=64,count=6):
  self.t=t;self.nodes=nodes;self.count=count;self.a=np.exp(t);self.b=np.exp(-t)
  th=2*np.pi*np.arange(nodes)/nodes
  self.boundary=self.a*np.cos(th)+1j*self.b*np.sin(th)
  if t<1e-10:
   self.sources=np.exp(-.4)*np.exp(1j*th)
  else:
   focal=np.sqrt(self.a**2-self.b**2);mu=np.arcsinh(self.b/focal)
   inner=max(mu-.4,.25*mu)
   self.sources=focal*np.cosh(inner)*np.cos(th)+1j*focal*np.sinh(inner)*np.sin(th)
  self.d0=abs(self.boundary[:,None]-self.sources[None,:]);self.scales=self.d0.min(axis=0)
  self.dist=[]
  for j in range(1,count):
   rot=np.exp(2j*np.pi*j/count)
   self.dist.append(abs((2.05+self.boundary)[:,None]-rot*(2.05+self.sources)[None,:]))
  self.dist=np.array(self.dist)
  self.characters=np.exp(2j*np.pi*np.arange(count)[:,None]*np.arange(1,count)[None,:]/count)
 def sector_arguments(self,z):
  b0=hankel1e(0,z*self.d0)*np.exp(1j*z*(self.d0-self.scales[None,:]))
  off=hankel1e(0,z*self.dist)*np.exp(1j*z*(self.dist-self.scales[None,None,:]))
  # Right multiplication by the isolated obstacle map inverse.
  rhs=off.reshape((-1,self.nodes))
  pre=solve(b0.T,rhs.T,assume_a='gen').T.reshape(off.shape)
  sectors=np.eye(self.nodes)[None,:,:]+np.einsum('lj,jmn->lmn',self.characters,pre)
  signs,_=np.linalg.slogdet(sectors)
  return np.angle(signs)
 def interaction(self,s,steps=100):
  ys=np.r_[np.geomspace(500.,1e-7,steps),0.]
  aa=np.array([self.sector_arguments(s+1j*y) for y in ys])
  un=np.unwrap(aa,axis=0)
  return float(un[-1].sum()/np.pi),float(np.max(abs(np.diff(un,axis=0))))
 def isolated_phase(self,s,far=36,check=False):
  m=np.arange(-far,far+1)
  inc=jv(m[None,:],s*abs(self.boundary)[:,None])*np.exp(1j*np.angle(self.boundary)[:,None]*m[None,:])
  b0=hankel1(0,s*self.d0)
  coef=solve(b0,-inc,assume_a='gen')
  farcoeff=jv(m[:,None],s*abs(self.sources)[None,:])*np.exp(-1j*m[:,None]*np.angle(self.sources)[None,:])
  scat=np.eye(len(m))+2*farcoeff@coef
  sign,_=np.linalg.slogdet(scat)
  unit=float(np.linalg.norm(scat.conj().T@scat-np.eye(len(m)),2))
  residual=None
  if check:
   angles=2*np.pi*(np.arange(3*self.nodes)+.31)/(3*self.nodes)
   bb=self.a*np.cos(angles)+1j*self.b*np.sin(angles)
   inc2=jv(m[None,:],s*abs(bb)[:,None])*np.exp(1j*np.angle(bb)[:,None]*m[None,:])
   residual=float(np.max(abs(hankel1(0,s*abs(bb[:,None]-self.sources[None,:]))@coef+inc2)))
  return float(np.angle(sign)),unit,residual

def main():
 p=argparse.ArgumentParser();p.add_argument('--nodes',type=int,default=64);p.add_argument('--frequency',type=float,default=8);p.add_argument('--steps',type=int,default=100)
 args=p.parse_args();s=args.frequency;ts=np.linspace(0,.5,51);raw=[];units=[]
 with threadpool_limits(limits=1):
  for t in ts:
   arg,unit,_=EllipseRing(t,args.nodes).isolated_phase(s)
   raw.append(arg);units.append(unit)
  raw=np.unwrap(raw);disk=single_loss(s,36);iso=disk-(raw-raw[0])/(2*np.pi)
  np.savez_compressed(f'ellipse_isolated_n{args.nodes}_s{s:g}.npz',t=ts,phase=iso,unitarity_errors=units)
  rows=[]
  for i in [0,5,10,20,30,40,50]:
   t=float(ts[i]);model=EllipseRing(t,args.nodes);inter,jump=model.interaction(s,args.steps)
   if jump>1.3:inter,jump=model.interaction(s,2*args.steps)
   _,unit,res=model.isolated_phase(s,check=True)
   total=6*iso[i]+inter;budget=1.5*s*s
   row=dict(t=t,semiaxes=[model.a,model.b],frequency=s,nodes=args.nodes,vertical_steps=args.steps,
    isolated_loss=float(iso[i]),interaction=inter,phase=float(total),budget=budget,deficit=float(total-budget),ratio=float(total/budget),
    max_vertical_step=jump,isolated_unitarity_error=unit,isolated_boundary_residual=res)
   rows.append(row);Path(f'ellipse_clusters_n{args.nodes}_s{s:g}.json').write_text(json.dumps(rows,indent=2));print(json.dumps(row),flush=True)
if __name__=='__main__':main()
