#!/usr/bin/env python3
"""Reconstructed conforming P2 Bloch solver; floating eigenvalues, not a certificate."""
import os
for name in ('OPENBLAS_NUM_THREADS', 'VECLIB_MAXIMUM_THREADS', 'OMP_NUM_THREADS'):
    os.environ[name] = '1'
os.environ.setdefault('PYTHONDONTWRITEBYTECODE', '1')
import argparse, collections, functools, json, math, platform, time
from fractions import Fraction as F
from pathlib import Path
import numpy as np
import scipy
from scipy.sparse import coo_matrix, save_npz
from scipy.sparse.linalg import eigsh
from scipy.linalg import eigh

HERE = Path(__file__).resolve().parent
MINT = ((6,-1,-1,0,-4,0),(-1,6,-1,0,0,-4),(-1,-1,6,-4,0,0),
        (0,0,-4,32,16,16),(-4,0,0,16,32,16),(0,-4,0,16,16,32))
EDGES = ((0,1),(1,2),(2,0))

def add(a,b): return tuple(x+y for x,y in zip(a,b))
def sub(a,b): return tuple(x-y for x,y in zip(a,b))
def mul(a,t): return tuple(x*t for x in a)
def midpoint(a,b): return mul(add(a,b),F(1,2))
def cross(a,b): return a[0]*b[1]-a[1]*b[0]

def face_mesh(v,t,n):
    if not t:
        yield from subdivide(v,2*n)
        return
    c=mul(add(add(v[0],v[1]),v[2]),F(1,3))
    m=[midpoint(v[i],v[(i+1)%3]) for i in range(3)]
    w=[add(c,mul(sub(x,c),t)) for x in m]
    for i in range(3):
        for tri in ((v[i],m[i],w[i]),(v[i],w[i],w[i-1]),(v[i],w[i-1],m[i-1])):
            yield from subdivide(tri,n)

def subdivide(v,n):
    a,b=sub(v[1],v[0]),sub(v[2],v[0])
    def p(i,j): return add(v[0],add(mul(a,F(i,n)),mul(b,F(j,n))))
    for i in range(n):
        for j in range(n-i):
            yield (p(i,j),p(i+1,j),p(i,j+1))
            if i+j<n-1:
                yield (p(i+1,j),p(i+1,j+1),p(i,j+1))

@functools.lru_cache(None)
def local_exact(a,b):
    d=cross(a,b)
    assert d>0
    area=d/2
    grad=((F(a[1]-b[1],d),F(b[0]-a[0],d)),
          (b[1]/d,-b[0]/d),(-a[1]/d,a[0]/d))
    G=[[sum(x*y for x,y in zip(u,v)) for v in grad] for u in grad]
    K=[[F(0) for j in range(6)] for i in range(6)]
    for i in range(3):
        for j in range(3): K[i][j]=area*G[i][j]*(1 if i==j else F(-1,3))
    for e,(i,j) in enumerate(EDGES,3):
        K[e][e]=4*area*sum(G[l][l] for l in range(3))/3
        K[i][e]=K[e][i]=4*area*G[i][j]/3
        K[j][e]=K[e][j]=4*area*G[j][i]/3
    for ei,e in enumerate(EDGES,3):
        for fi,f in enumerate(EDGES,3):
            if ei!=fi:
                i=next(iter(set(e)-set(f))); j=next(iter(set(f)-set(e)))
                K[ei][fi]=8*area*G[i][j]/3
    M=[[area*F(x,180) for x in row] for row in MINT]
    return K,M,area

def make_mesh(n,h=F(7,4),t=F(7,50),scale=F(1)):
    v0=(F(0),F(0)); v1=(F(1),F(0)); v2=(F(0),F(1)); v3=(F(1),F(1))
    triangles=list(face_mesh((v0,v1,v2),t,n))+list(face_mesh((v1,v3,v2),F(0),n))
    edge_count=collections.Counter(tuple(sorted((tri[i],tri[j]))) for tri in triangles for i,j in EDGES)
    assert all(x in (1,2) for x in edge_count.values())
    def outer(a,b): return any(a[k]==b[k] and a[k] in (0,1) for k in range(2))
    hole_edges=[e for e,c in edge_count.items() if c==1 and not outer(*e)]
    hole_nodes=set(p for a,b in hole_edges for p in (a,b,midpoint(a,b)))
    local_nodes=[tuple(tri)+tuple(midpoint(tri[i],tri[j]) for i,j in EDGES) for tri in triangles]
    nodes=sorted(set(p for ns in local_nodes for p in ns)); ids={p:i for i,p in enumerate(nodes)}
    reps=sorted(set(tuple(x%1 for x in p) for p in nodes if p not in hole_nodes))
    rid={p:i for i,p in enumerate(reps)}
    dof=np.array([-1 if p in hole_nodes else rid[tuple(x%1 for x in p)] for p in nodes])
    wraps=np.array([[int(x//1) for x in p] for p in nodes])
    def physical(p): return (scale*(2*p[0]+p[1]),scale*h*p[1])
    rows=[]; cols=[]; kval=[]; mval=[]; diffs=[]; exact_area=F(0)
    for ns in local_nodes:
        pts=[physical(p) for p in ns[:3]]
        K,M,ar=local_exact(sub(pts[1],pts[0]),sub(pts[2],pts[0])); exact_area+=ar
        ni=[ids[p] for p in ns]
        for i in range(6):
            ii=ni[i]
            if dof[ii]<0: continue
            for j in range(6):
                jj=ni[j]
                if dof[jj]<0: continue
                rows.append(dof[ii]); cols.append(dof[jj]); kval.append(float(K[i][j])); mval.append(float(M[i][j]))
                diffs.append(wraps[jj]-wraps[ii])
    expected=scale**2*(2*h-h*t*t/4)
    assert exact_area==expected
    expected_dof=26*n*n-3*n-1 if t else 16*n*n
    assert len(reps)==expected_dof,(len(reps),expected_dof)
    return dict(n=n,h=str(h),t=str(t),scale=str(scale),area=str(exact_area),
                triangles=triangles,nodes=nodes,local_nodes=local_nodes,hole_nodes=hole_nodes,
                reps=reps,dof=dof,wraps=wraps,rows=np.array(rows),cols=np.array(cols),
                kval=np.array(kval),mval=np.array(mval),diffs=np.array(diffs),dim=len(reps))

def matrices(mesh,theta):
    phase=np.exp(1j*(mesh['diffs']@np.asarray(theta)))
    args=(mesh['rows'],mesh['cols']); shape=(mesh['dim'],)*2
    K=coo_matrix((mesh['kval']*phase,args),shape=shape).tocsc()
    M=coo_matrix((mesh['mval']*phase,args),shape=shape).tocsc()
    return K,M

def solve(mesh,theta,k=52,method='sparse',vectors=False,tol=2e-11):
    K,M=matrices(mesh,theta)
    if method=='dense':
        w,v=eigh(K.toarray(),M.toarray(),subset_by_index=(0,k-1),driver='gvx')
    else:
        # Fixed nonrandom starting vector and shift below the nonnegative spectrum.
        v0=np.cos(np.arange(mesh['dim'])*0.731)+1j*np.sin(np.arange(mesh['dim'])*0.317)
        w,v=eigsh(K,k=k,M=M,sigma=-1.,which='LM',tol=tol,ncv=min(mesh['dim'],max(2*k+1,100)),v0=v0)
        order=np.argsort(w); w=w[order]; v=v[:,order]
    Kv=K@v; Mv=M@v
    residual=np.linalg.norm(Kv-Mv*w,axis=0)/(np.linalg.norm(Kv,axis=0)+np.abs(w)*np.linalg.norm(Mv,axis=0)+1e-25)
    orth=np.max(np.abs(v.conj().T@Mv-np.eye(k)))
    return w,dict(relative_residual_max=float(residual.max()),mass_orthogonality_max=float(orth)),v if vectors else None

def free_spectrum(theta,h=1.75,k=52):
    # |B^{-T}(theta+2*pi*m)|^2, all m in [-12,12]^2.
    # Omitted |m_i|>=13 forces physical norm >= 24*pi/|v_i| > sqrt(120).
    a=np.array([(theta[0]+2*np.pi*i,theta[1]+2*np.pi*j) for i in range(-12,13) for j in range(-12,13)])
    x=a[:,0]/2; y=(a[:,1]-a[:,0]/2)/h
    return np.sort(x*x+y*y)[:k]

def save_mesh(mesh,path):
    ids={p:i for i,p in enumerate(mesh['nodes'])}
    data={k:mesh[k] for k in ('n','h','t','scale','area','dim')}
    data.update(coordinate_system='x=scale*(2*u+v), y=scale*h*v',
                nodes_uv=[[str(x) for x in p] for p in mesh['nodes']],
                p2_elements=[[ids[p] for p in ns] for ns in mesh['local_nodes']],
                dirichlet_nodes=sorted(ids[p] for p in mesh['hole_nodes']),
                periodic_dof=mesh['dof'].tolist(),wraps=mesh['wraps'].tolist())
    path.write_text(json.dumps(data,separators=(',',':'))+'\n')

def grid_run(n,g,offset=0.,emax=120.,k=52):
    if offset not in (0.,0.5):
        raise ValueError('Time-reversal cache requires offset 0 or 0.5.')
    label=f'n{n}_g{g}'+('_shift' if offset else '')
    folder=HERE/'data'; folder.mkdir(exist_ok=True)
    dest=folder/(label+'.npz')
    if dest.exists(): raise FileExistsError(dest)
    started=time.time(); mesh=make_mesh(n)
    save_mesh(mesh,folder/f'mesh_n{n}.json')
    phases=2*np.pi*(np.array([(i,j) for i in range(g) for j in range(g)])+offset)/g
    spectra=[]; free=[]; residuals=[]; orth=[]
    # Reuse exact time-reversed sampled points; controls solve both independently.
    cache={}; computed=0
    for index,theta in enumerate(phases):
        i,j=divmod(index,g); partner=((int(-i-2*offset)%g),(int(-j-2*offset)%g))
        if partner in cache:
            w,err=cache[partner]
        else:
            w,err,_=solve(mesh,theta,k)
            cache[(i,j)]=(w,err); computed+=1
        spectra.append(w); free.append(free_spectrum(theta,k=k))
        residuals.append(err['relative_residual_max']); orth.append(err['mass_orthogonality_max'])
        if (index+1)%50==0: print(label,index+1,'/',g*g,'elapsed',round(time.time()-started,1),flush=True)
    spectra=np.array(spectra); free=np.array(free)
    assert np.all((spectra>emax).sum(axis=1)>=5),'Insufficient guard eigenvalues'
    np.savez_compressed(dest,phases=phases,eigenvalues=spectra,free_eigenvalues=free,
                        residuals=residuals,mass_orthogonality=orth)
    report=dict(n=n,g=g,offset=offset,emax=emax,k=k,area=mesh['area'],dof=mesh['dim'],
                triangles=len(mesh['triangles']),solves=computed,phase_points=g*g,
                minimum_guard_count=int((spectra>emax).sum(axis=1).min()),
                smallest_last_eigenvalue=float(spectra[:,-1].min()),
                max_relative_residual=max(residuals),max_mass_orthogonality=max(orth),
                elapsed_seconds=time.time()-started,status='floating-point discovery; no certification',
                python=platform.python_version(),numpy=np.__version__,scipy=scipy.__version__)
    (folder/(label+'.json')).write_text(json.dumps(report,indent=2)+'\n')
    print(json.dumps(report),flush=True)

if __name__=='__main__':
    p=argparse.ArgumentParser(); p.add_argument('--n',type=int,required=True); p.add_argument('--g',type=int,required=True)
    p.add_argument('--offset',type=float,default=0.); p.add_argument('--emax',type=float,default=120.)
    p.add_argument('--k',type=int,default=52)
    a=p.parse_args(); grid_run(a.n,a.g,a.offset,a.emax,a.k)
