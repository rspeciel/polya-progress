"""Floating diagnostics on exact separable spectra; not certificates.

The finite rectangle counterexample has a separate rational certificate.
Bessel zeros here are SciPy floating values. No PDE discretization is used.
"""
from pathlib import Path
import json
import numpy as np
from scipy.special import jn_zeros
from scipy.optimize import minimize_scalar


def disk(cutoff: float, orders: int, radial: int):
    vals=[]
    for n in range(orders):
        for z in jn_zeros(n,radial):
            if z < cutoff:
                E=z*z
                p=4/E if n==0 else 2*(n+1)/E
                vals.extend([(E,p)]*(1 if n==0 else 2))
    v=np.array(sorted(vals)); ev=v[:,0]; p=v[:,1]
    k=np.arange(1,len(v)+1)
    S=np.cumsum(ev); B=np.cumsum(p); R=1-4*np.cumsum(p/ev)
    cuts=np.r_[np.where(np.diff(ev)>1e-7)[0],len(ev)-1]
    mean=S/(k*ev); delta=2*mean-1
    rows=[]
    for i in cuts:
        E=ev[i]; kk=int(k[i]); r=mean[i]
        n=np.arange(1,int(2*np.sqrt(E)/np.pi)+1)
        strip=.5*np.sqrt(np.maximum(0,E-(np.pi*n/2)**2)).sum()
        rows.append(dict(k=kk,E=float(E),r=float(r),B=float(B[i]),R=float(R[i]),
          inradius_strip_gap=float(kk-strip),
          linear_ratio=float(R[i]*E/(kk*delta[i])) if delta[i]>0 else None,
          full_shadow_ratio=float(R[i]*E/(2*kk*(1-1/(4*r-1)))) if r>.5 else None,
          cut_mean_bridge_ratio=float(B[i]/(kk*(1-1/(4*r-1)))) if r>.5 else None))
    return {
      'parameters':dict(radius=1,zero_cutoff=cutoff,angular_orders=orders,radial_zeros=radial),
      'eigenvalue_count':len(v),'complete_cuts':len(cuts),
      'max_inradius_strip_gap':max(rows,key=lambda x:x['inradius_strip_gap']),
      'minimum_linear_ratio':min((x for x in rows if x['linear_ratio'] is not None),key=lambda x:x['linear_ratio']),
      'minimum_full_shadow_ratio':min((x for x in rows if x['full_shadow_ratio'] is not None),key=lambda x:x['full_shadow_ratio']),
      'third_cut':next(x for x in rows if x['k']==3)
    }


def rectangle(length: float, zmax: float = 10):
    vals=[]
    for m in range(1,int(length*zmax)+1):
      for n in range(1,int(zmax)+1):
        alpha=m*np.pi/length; beta=n*np.pi
        E=alpha*alpha+beta*beta
        if E > (np.pi*zmax)**2+1e-10: continue
        cx=1/np.tanh(beta*length/2) if m%2 else np.tanh(beta*length/2)
        cy=1/np.tanh(alpha/2) if n%2 else np.tanh(alpha/2)
        p=4*alpha*alpha*beta/(length*E*E)*cx+4*beta*beta*alpha/(E*E)*cy
        vals.append((E,p,m,n))
    vals.sort();v=np.array(vals);ev=v[:,0];p=v[:,1]
    S=np.cumsum(ev); B=np.cumsum(p);R=length/np.pi-4*np.cumsum(p/ev)
    cuts=np.r_[np.where(np.diff(ev)>1e-7)[0],len(ev)-1]
    rows=[]
    for i in cuts:
      k=int(i)+1;E=ev[i];r=S[i]/(k*E)
      if r>.5:
        rows.append(dict(length=length,k=k,E=float(E),r=float(r),
          E_R_over_B=float(E*R[i]/B[i]),
          full_shadow_ratio=float(E*R[i]/(2*k*(1-1/(4*r-1)))),
          linear_ratio=float(E*R[i]/(k*(2*r-1))),
          t=float(length*E/(4*np.pi*k))))
    return dict(parameters=dict(length=length,width=1,zmax=zmax),eigenvalue_count=len(v),complete_cuts=len(cuts),
      minimum_full_shadow_ratio=min(rows,key=lambda x:x['full_shadow_ratio']),
      minimum_E_R_over_B=min(rows,key=lambda x:x['E_R_over_B']),
      certified_example_diagnostic=next((x for x in rows if x['k']==111),None) if length==100 else None)


def main():
    bands=[]
    for m in range(1,201):
      ns=np.arange(1,m+1)
      f=lambda z:np.pi*z/4-np.sqrt(np.maximum(0,z*z-ns*ns)).sum()/z
      opt=minimize_scalar(f,bounds=(m+1e-12,m+1-1e-12),method='bounded',options={'xatol':1e-13})
      bands.append(dict(band=m,z=float(opt.x),deficit_over_z=float(opt.fun)))
    rects=[rectangle(x) for x in [1,1.1,1.25,1.5,2,3,5,10,20,50,100]]
    result=dict(status='floating diagnostics, except where a separate exact certificate is supplied',
      disk_150=disk(150,150,150),disk_100=disk(100,110,100),
      rectangles=rects,quarter_circle_band_minima=bands,
      smallest_quarter_circle_value=min(bands,key=lambda x:x['deficit_over_z']))
    Path(__file__).with_name('finite_diagnostics.json').write_text(json.dumps(result,indent=2))
    print(json.dumps(dict(
      disk_150_counts=[result['disk_150']['eigenvalue_count'],result['disk_150']['complete_cuts']],
      disk_third_cut=result['disk_150']['third_cut'],
      rectangle_111=rects[-1]['certified_example_diagnostic'],
      rectangle_smallest_full_shadow_ratio=min((r['minimum_full_shadow_ratio'] for r in rects),key=lambda x:x['full_shadow_ratio']),
      quarter_circle_minimum=result['smallest_quarter_circle_value']),indent=2))


if __name__=='__main__':main()
