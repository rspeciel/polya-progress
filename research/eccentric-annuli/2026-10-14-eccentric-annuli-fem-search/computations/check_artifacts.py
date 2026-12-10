#!/usr/bin/env python3
"""Replay algebraic and geometric diagnostics from every saved FEM mesh.

These floating checks do not validate rounding or certify spectral completeness.
"""
import hashlib,json
from pathlib import Path
import numpy as np
HERE=Path(__file__).resolve().parent

def audit(v):
    g=v['geometry'];r=g['r'];d=g['eta']*(1-r);center=np.array([d,0.]);p=Path(v['artifact']);z=np.load(p);pts=z['p'].T;tri=pts[z['t'].T]
    assert 0<r<1 and 0<=d<1-r
    assert np.max(np.linalg.norm(pts,axis=1))<=1+1e-12
    sides=np.roll(tri,-1,axis=1)-tri
    diff=center-tri
    signs=sides[:,:,0]*diff[:,:,1]-sides[:,:,1]*diff[:,:,0]
    contains=np.all(signs>0,axis=1)|np.all(signs<0,axis=1)
    assert not contains.any()
    t=np.clip(np.sum(diff*sides,axis=2)/np.sum(sides*sides,axis=2),0,1)
    distance=np.linalg.norm(tri+t[:,:,None]*sides-center,axis=2)
    hole_clearance=float(distance.min()-r)
    assert hole_clearance>=-2e-12
    a=tri[:,1]-tri[:,0];b=tri[:,2]-tri[:,0];area=np.abs(a[:,0]*b[:,1]-a[:,1]*b[:,0]).sum()/2
    assert 0<area<np.pi*(1-r*r)
    assert abs(area-v['polygon_area'])<1e-10
    vals=z['eigenvalues'];ratios=(1-r*r)*vals/(4*np.arange(1,len(vals)+1))
    assert np.all(vals>0) and np.all(np.diff(vals)>=0)
    assert np.array_equal(vals,np.array(v['eigenvalues']))
    assert np.max(abs(ratios-z['ratios']))<1e-12
    assert abs(np.max(z['relative_residuals'])-v['max_relative_residual'])<1e-15
    assert v['max_relative_residual']<1e-7 and v['mass_gram_error']<1e-6
    n=v['report_count'];k=int(np.argmin(ratios[:n]))+1
    assert k==v['report_best_rank']
    return dict(id=v['id'],sha256=hashlib.sha256(p.read_bytes()).hexdigest(),triangles=len(tri),hole_clearance=hole_clearance,outer_vertex_margin=float(1-np.max(np.linalg.norm(pts,axis=1))),area=float(area),relative_residual=v['max_relative_residual'])

def main():
    vs=[json.loads(s) for p in sorted((HERE/'data').glob('*results.jsonl')) for s in p.read_text().splitlines()]
    errors=[v for v in vs if 'error' in v];good=[v for v in vs if 'error' not in v]
    checked=[audit(v) for v in good]
    assert len({v['id'] for v in good})==len(good)
    out=dict(status='floating artifact, mesh-containment, normalization and residual replay; no interval spectral certificate',checked_count=len(checked),errors=errors,max_relative_residual=max(v['relative_residual'] for v in checked),smallest_hole_clearance=min(v['hole_clearance'] for v in checked),checks=checked)
    (HERE/'artifact_audit.json').write_text(json.dumps(out,indent=2)+'\n');print({k:v for k,v in out.items() if k!='checks'})
if __name__=='__main__':main()
