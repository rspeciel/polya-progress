"""Exploratory disk scattering-phase values (the accompanying proof is analytic).
Branches start at delta_m(0)=0 and are unwrapped on a frequency mesh.
The finite angular tail is NOT certified by this numerical script.
"""
import json
import numpy as np
from scipy.special import hankel1

def calculate(max_order=60,step=.005):
    grid=np.arange(step,20+step/2,step)
    H=hankel1(np.arange(max_order+1)[None,:],grid[:,None])
    phase=np.unwrap(np.angle(H),axis=0)+np.pi/2
    xi=(phase[:,0]+2*phase[:,1:].sum(axis=1))/np.pi
    out=[]
    for s in [.1,.5,1.,2.,5.,10.,20.]:
        i=int(round(s/step))-1
        out.append({'s':s,'max_order':max_order,'step':step,
                    'phase_loss':float(xi[i]),'area_budget':s*s/4,
                    'excess_loss':float(xi[i]-s*s/4)})
    return out

if __name__=='__main__':print(json.dumps(calculate(),indent=2))
