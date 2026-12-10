"""Generate rational P1 trial vectors. Requires NumPy. Only the verifier is evidential."""
from pathlib import Path
import gzip
import struct
import argparse
import numpy as np
from verify_clock_cell import CERTIFICATE, THRESHOLD, rectangle, triangles, vertex, moments, upper


def condensed_mesh(n, mesh, energy):
    h = n**3
    ids = np.arange((n+1)**2).reshape(n+1,n+1)
    coordinates = np.array([vertex(i,j,n) for i in range(n+1) for j in range(n+1)])/h
    form = np.zeros(((n+1)**2,(n+1)**2))
    for nodes,d,gx,gy in mesh:
        grads = np.array([gx,gy],float)
        stiffness = grads.T@grads/(2*d)
        mass = (np.eye(3)+1)*d/(24*h*h)
        form[np.ix_(nodes,nodes)] += stiffness-energy*mass
    ins = ids[1:-1,1:-1].ravel()
    sides = [ids[0,1:-1],ids[n,1:-1],ids[1:-1,0],ids[1:-1,n]]
    edges = np.concatenate(sides)
    coupling = form[np.ix_(ins,edges)]
    harmonic = -np.linalg.solve(form[np.ix_(ins,ins)],coupling)
    schur = form[np.ix_(edges,edges)]+coupling.T@harmonic
    return ins,edges,coordinates,harmonic,schur


def trial(n,geom,x,y):
    ins,edges,coordinates,harmonic,schur = geom
    m = n-1
    omega = np.exp(2j*np.pi/3)
    # Trace order left/right/bottom/top; rows are internal sheet coordinates.
    edge_map = np.zeros((3,4*m,6*m),complex)
    for s in range(3):
        for side,(component,phase) in enumerate([(s,1),(s,omega**s*np.exp(1j*x)),(s+3,1),((s-1)%3+3,np.exp(1j*y))]):
            edge_map[s,side*m:(side+1)*m,component*m:(component+1)*m] = phase*np.eye(m)
    small = sum(A.conj().T@schur@A for A in edge_map)
    _,Q = np.linalg.eigh(small)
    edge_values = edge_map@Q[:,0]
    functions = np.zeros((3,(n+1)**2),complex)
    functions[:,edges] = edge_values
    functions[:,ins] = edge_values@harmonic.T
    # Put values into the fixed clock/shift gauge, then interpolate again.
    functions *= np.exp(-1j*(coordinates@np.array([x,y])))
    free = functions.reshape(3,n+1,n+1)[:,:n,:n].reshape(3,n*n)[:,1:].T
    scale = 1000000 / np.abs(free).max()
    return np.stack((np.rint(scale*free.real),np.rint(scale*free.imag/np.sqrt(3))),axis=-1).astype('<i4').ravel()


def main():
    p = argparse.ArgumentParser()
    p.add_argument('--mesh',type=int,default=24)
    p.add_argument('--twists',type=int,default=10)
    p.add_argument('--output',type=Path,default=CERTIFICATE)
    args = p.parse_args()
    n,q = args.mesh,args.twists
    mesh=triangles(n); geom=condensed_mesh(n,mesh,4.1); blocks=[]; worst=0
    for i in range(q):
        for j in range(q):
            vertices=rectangle(q,i,j)
            x,y=(sum(float(v[k]) for v in vertices)/4 for k in (0,1))
            vec=trial(n,geom,x,y)
            mom=moments(n,mesh,vec.tolist())
            bound=max(upper(mom,*v) for v in vertices)
            worst=max(worst,float(bound))
            if bound>=THRESHOLD: print('insufficient at',i,j,float(bound),flush=True)
            blocks.append(vec.tobytes())
    print('Largest upper bound',worst,flush=True)
    if worst>=float(THRESHOLD):return
    data=b'ABP1v001'+struct.pack('<2H',n,q)+b''.join(blocks)
    args.output.write_bytes(gzip.compress(data,compresslevel=9,mtime=0))

if __name__=='__main__':
    main()
