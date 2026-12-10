#!/usr/bin/env python3
"""Full shared-chamber projected DtN diagnostic. Standard library only.
Floating matrices/eigenvalues are NOT interval or continuum certificates.
"""
import cmath,json,math
from pathlib import Path
PI=math.pi
AREA=1.49
E=24991*PI*PI/900
A,B,W,H,D=.1,.05,.8,1.,.6
LEFTS=(.25,.65)

def sinc(x):
    return math.sin(x)/x if abs(x)>1e-10 else 1-x*x/6+x**4/120

def overlap(xi,r,left):
    """Integral of normalized mouth sine times exp(+i*xi*x)."""
    beta=r*PI/A
    p=(xi+beta)*A/2; m=(xi-beta)*A/2
    return math.sqrt(2/A)*cmath.exp(1j*xi*left)*A/(2j)*(cmath.exp(1j*p)*sinc(p)-cmath.exp(1j*m)*sinc(m))

def diag(xi,length):
    z=xi*xi-E
    if z>0:
        k=math.sqrt(z); return k/math.tanh(length*k)
    if z<0:
        k=math.sqrt(-z); return k/math.tan(length*k)
    return 1/length

def off(xi,length):
    z=xi*xi-E
    if z>0:
        k=math.sqrt(z); t=length*k
        return -2*k*math.exp(-t)/(1-math.exp(-2*t))
    if z<0:
        k=math.sqrt(-z); return -k/math.sin(length*k)
    return -1/length

def outer_add(mat,vec,weight):
    for i in range(len(vec)):
        for j in range(i+1):
            val=weight*(vec[i].conjugate()*vec[j]).real
            mat[i][j]+=val
            if i!=j: mat[j][i]+=val

def jacobi(matrix):
    """Real symmetric cyclic Jacobi; report remaining off-diagonal Frobenius norm."""
    v=[row[:] for row in matrix]; n=len(v)
    for sweep in range(80):
        changed=False
        for p in range(n):
            for q in range(p+1,n):
                if abs(v[p][q]) < 1e-13: continue
                changed=True
                tau=(v[q][q]-v[p][p])/(2*v[p][q])
                t=math.copysign(1.,tau)/(abs(tau)+math.sqrt(1+tau*tau))
                c=1/math.sqrt(1+t*t); s=t*c
                pp,qq,pq=v[p][p],v[q][q],v[p][q]
                v[p][p]=pp-t*pq; v[q][q]=qq+t*pq; v[p][q]=v[q][p]=0.
                for k in range(n):
                    if k in (p,q): continue
                    kp,kq=v[k][p],v[k][q]
                    v[k][p]=v[p][k]=c*kp-s*kq
                    v[k][q]=v[q][k]=s*kp+c*kq
        if not changed: break
    residue=math.sqrt(sum(v[i][j]**2 for i in range(n) for j in range(n) if i!=j))
    return sorted(v[i][i] for i in range(n)),residue,sweep+1

def run(traces,cutoff):
    ports=[(left,r) for left in LEFTS for r in range(1,traces+1)]
    n=len(ports); strip=[[0.]*n for _ in range(n)]; chamber=[[0.]*n for _ in range(n)]
    # Time reversal pairs n and -n exactly in the mathematical expression.
    for mode in range(cutoff+1):
        xi=2*PI*mode
        outer_add(strip,[overlap(xi,r,left) for left,r in ports],diag(xi,H)*(1 if mode==0 else 2))
    for mode in range(1,cutoff+1):
        xi=PI*mode/W
        vec=[complex(math.sqrt(2/W)*(cmath.exp(-1j*xi*.1)*overlap(xi,r,left)).imag) for left,r in ports]
        outer_add(chamber,vec,diag(xi,D))
    matrix=[[0.]*(2*n) for _ in range(2*n)]
    for i in range(n):
        for j in range(n): matrix[i][j]=strip[i][j]; matrix[n+i][n+j]=chamber[i][j]
        xi=ports[i][1]*PI/A
        matrix[i][i]+=diag(xi,B); matrix[n+i][n+i]+=diag(xi,B)
        matrix[i][n+i]=matrix[n+i][i]=off(xi,B)
    # Derived analytic norm bounds for the positive omitted horizontal tails.
    beta2=sum((r*PI/A)**2 for r in range(1,traces+1))
    tail_strip=64*beta2/(9*A*PI**3*cutoff**2)
    tail_chamber=512*W*W*beta2/(9*A*PI**3*cutoff**2)
    assert min(2*PI*(cutoff+1),PI*(cutoff+1)/W)>max(2*traces*PI/A,math.sqrt(E),1/H,1/D)
    vals,residue,sweeps=jacobi(matrix)
    upper=[row[:] for row in matrix]
    for i in range(n): upper[i][i]+=tail_strip;upper[n+i][n+i]+=tail_chamber
    uvals,uresidue,usweeps=jacobi(upper)
    return {'local_traces':traces,'dimension':2*n,'horizontal_cutoff':cutoff,'matrix':matrix,'eigenvalues':vals,'jacobi_offdiagonal_norm':residue,'jacobi_sweeps':sweeps,'positive_tail_norm_bounds':{'strip':tail_strip,'chamber':tail_chamber},'upper_comparison_eigenvalues':uvals,'upper_jacobi_offdiagonal_norm':uresidue,'observed_negative_index_truncated':sum(x<0 for x in vals),'observed_negative_index_upper_comparison':sum(x<0 for x in uvals)}

def main():
    cases=[run(3,512),run(3,1024),run(6,1024),run(9,2048)]
    result={'status':'Floating diagnostic with analytic tail formula; no rounding certificate, full-interface upper index or phase integration','geometry':{'period':'1','strip_height':'1','chamber_width':'4/5','chamber_depth':'3/5','neck_width':'1/10','neck_length':'1/20','mouth_centers':['3/10','7/10'],'area':'149/100'},'energy_over_pi_squared':'24991/900','phase':0,'separated_count':26,'area_budget_float':AREA*E/(4*PI),'negative_directions_required_for_pointwise_surplus':7,'cases':cases}
    Path(__file__).with_name('shared_chamber_output.json').write_text(json.dumps(result,indent=2)+'\n')
    for row in cases: print({k:row[k] for k in ['local_traces','horizontal_cutoff','observed_negative_index_truncated','observed_negative_index_upper_comparison','positive_tail_norm_bounds']})
if __name__=='__main__': main()
