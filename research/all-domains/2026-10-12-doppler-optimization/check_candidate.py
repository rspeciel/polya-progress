"""Independent sampled checks of saved dyadic data; not interval certification."""
import argparse
from fractions import Fraction
import json
from pathlib import Path

import numpy as np

from optimize import DopplerDual, GradientDual, evaluator, native_scalar, local_points


def load(path):
    d=json.loads(Path(path).read_text())
    h=d['h_num']/d['h_den'];hs=d['hs_num']/d['hs_den'];sc=2**d['scale']
    klass=GradientDual if 'G' in d else DopplerDual
    D=klass([a/b for a,b in d['kappas']],np.arange(len(d['V']))*h,np.arange(len(d['mu']))*hs)
    x=np.r_[d['V'],np.asarray(d['W']).ravel(),d['mu'],d.get('G',[])]/sc
    hh=Fraction(d['h_num'],d['h_den'])
    vv=np.asarray(d['V'],dtype=object)+np.asarray(d['W'],dtype=object).sum(axis=0)
    if 'G' in d:vv=vv+np.asarray(d['G'],dtype=object)
    cost=Fraction(int(vv[0]),3)*hh*hh
    cost+=sum((2*i*int(vv[i])*hh*hh for i in range(1,len(vv)-1)),Fraction(0))
    cost+=Fraction((3*len(vv)-4)*int(vv[-1]),3)*hh*hh
    return d,D,x,cost/sc


def main():
    p=argparse.ArgumentParser();p.add_argument('certificate');p.add_argument('--native');p.add_argument('--local',type=int,default=100)
    a=p.parse_args();d,D,x,cost=load(a.certificate);F=evaluator(D,x)
    if a.native:F.scalar=native_scalar(D,x,a.native)
    q=np.r_[np.geomspace(1e-9,.03,100),np.arange(1/2048,2.201,1/1024)]
    s=np.r_[np.geomspace(1e-9,1/512,50),np.arange(1/512,1.001,1/512)]
    qq,ss=np.meshgrid(q,s,indexing='ij');qq=qq.ravel();ss=ss.ravel()
    v=F(qq,ss);i=np.argmin(v);grid=[float(v[i]),float(qq[i]),float(ss[i])]
    qk=[];sk=[]
    for s0 in np.arange(1,33)/32:
        for k in D.kappas:
            aa=np.hypot(k,s0);B=aa+k;Bp=aa-k
            if k<0:B=s0*s0/Bp
            elif k>0:Bp=s0*s0/B
            z=np.r_[D.qk-B,B-D.qk,D.qk+Bp];z=z[(z>1e-9)&(z<2.2)]
            qk.extend(z);sk.extend(np.full(len(z),s0))
    qk=np.array(qk);sk=np.array(sk);v=F(qk,sk);i=np.argmin(v);kinks=[float(v[i]),float(qk[i]),float(sk[i])]
    rng=np.random.default_rng(20261013)
    local=local_points(F,rng,a.local,diverse=True)
    q=np.exp(rng.uniform(np.log(1e-9),np.log(2.2),1000));s=np.exp(rng.uniform(np.log(1e-9),0,1000))
    vector=F(q,s);matrix=D.rows(q,s)@x-1
    errors={'row_vector_relative_max':float(np.max(abs(matrix-vector)/(1+abs(vector))))}
    mask=abs(vector)<100
    errors['row_vector_absolute_max_where_R_abs_below_100']=float(np.max(abs(matrix[mask]-vector[mask])))
    if a.native:
        scalar=np.array([F.scalar(q0,s0) for q0,s0 in zip(q,s)])
        errors['native_vector_relative_max']=float(np.max(abs(scalar-vector)/(1+abs(vector))))
        errors['native_vector_absolute_max_where_R_abs_below_100']=float(np.max(abs(scalar[mask]-vector[mask])))
    mn=min(grid[0],kinks[0],local[0][0])
    out={'status':'floating-point diagnostics only; no global feasibility or rigorous coefficient claim',
         'certificate':str(a.certificate),'exact_cost':str(cost),'cost':float(cost),'grid_min':grid,'kink_min':kinks,
         'local_minima':local,'sampled_adjusted_coefficient':4*(1+min(0,mn))/float(cost),
         'gradient_max':max(d.get('G',[0]))/2**d['scale'],'evaluator_checks':errors}
    dest=Path(a.certificate).with_suffix('.sampled-check.json');dest.write_text(json.dumps(out,indent=2))
    shown=dict(out);shown['local_minima']=local[:3];shown['receipt']=str(dest);print(json.dumps(shown,indent=2))


if __name__=='__main__':main()
