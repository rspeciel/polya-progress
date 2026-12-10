#!/usr/bin/env python3
"""Floating conforming P2 Ritz search on polygonal subsets of circular domains.

Outer polygon is inscribed; hole polygons are circumscribed. Comparing Ritz
values with the ORIGINAL circular area gives a valid variational strategy in
exact arithmetic. Floating results are diagnostic, not interval certificates.
"""
import argparse
import json
import math
import platform
import time
from pathlib import Path

import numpy as np
import scipy
from scipy.sparse.linalg import eigsh
from scipy.special import jn_zeros
import skfem
from skfem import Basis, ElementTriP2, MeshTri, asm
from skfem.models.poisson import laplace, mass
import triangle


def geometry(c):
    centers = np.asarray(c['centers'], float).reshape(-1, 2)
    radii = np.asarray(c['radii'], float)
    outer = 1.0 - np.linalg.norm(centers, axis=1) - radii
    gaps = []
    for i in range(len(radii)):
        for j in range(i):
            gaps.append(np.linalg.norm(centers[i] - centers[j]) - radii[i] - radii[j])
    if len(radii):
        assert min(radii) > 0 and min(outer) > 0
    if gaps:
        assert min(gaps) > 0
    a = 1.0 - np.dot(radii, radii)
    assert a > 0
    return centers, radii, {
        'holes': len(radii), 'area_fraction': float(a),
        'perimeter_ratio': float(sum(radii)),
        'outer_gap': float(min(outer)) if len(radii) else None,
        'pair_gap': float(min(gaps)) if gaps else None,
    }


def polygon_mesh(c, max_area, level):
    centers, radii, info = geometry(c)
    minimum_gap = min([x for x in [info['outer_gap'], info['pair_gap']] if x is not None], default=1.)
    outer_n = max(128 * 2**level, int(math.ceil(math.pi / math.sqrt(minimum_gap / 8))))
    outer_n = 4 * math.ceil(outer_n / 4)
    outer_r = 1.0 - 1e-11
    angles = 2 * math.pi * np.arange(outer_n) / outer_n
    points = [outer_r * np.c_[np.cos(angles), np.sin(angles)]]
    segments = [np.c_[np.arange(outer_n), np.roll(np.arange(outer_n), -1)]]
    hole_ns = []
    offset = outer_n
    for center, r in zip(centers, radii):
        allowance = min(.005 * r, minimum_gap / 16) / 4**level
        n = max(24 * 2**level, math.ceil(math.pi / math.acos(r / (r + allowance))))
        n = 4 * math.ceil(n / 4)
        rc = r / math.cos(math.pi / n) * (1 + 1e-11)
        assert np.linalg.norm(center) + rc < outer_r * math.cos(math.pi / outer_n)
        # Vertices half a step beyond the tangent normals. Clockwise holes.
        theta = -(2 * np.arange(n) + 1) * math.pi / n
        points.append(center + rc * np.c_[np.cos(theta), np.sin(theta)])
        segments.append(offset + np.c_[np.arange(n), np.roll(np.arange(n), -1)])
        offset += n
        hole_ns.append(n)
    vertices = np.concatenate(points)
    data = {'vertices': vertices, 'segments': np.concatenate(segments)}
    if len(radii):
        data['holes'] = centers
    out = triangle.triangulate(data, f'pq28a{max_area:.12f}Q')
    mesh = MeshTri(out['vertices'].T, out['triangles'].T)
    x = mesh.p[:, mesh.t]
    cross = (x[0,1]-x[0,0])*(x[1,2]-x[1,0]) - (x[1,1]-x[1,0])*(x[0,2]-x[0,0])
    area_mesh = abs(cross).sum() / 2
    area_polygon = .5 * outer_n * outer_r**2 * math.sin(2*math.pi/outer_n)
    for r, n in zip(radii, hole_ns):
        area_polygon -= n * r*r * math.tan(math.pi/n) * (1+1e-11)**2
    assert abs(area_mesh-area_polygon) < 1e-9
    assert area_mesh < math.pi * info['area_fraction']
    centroids = x.mean(axis=1).T
    for center, r in zip(centers, radii):
        assert np.min(np.linalg.norm(centroids-center, axis=1)) > r
    info.update({'outer_sides': outer_n, 'hole_sides': hole_ns,
                 'polygon_area': float(area_mesh),
                 'area_loss_fraction': float(1-area_mesh/(math.pi*info['area_fraction']))})
    return mesh, info


def solve(c, outdir, tag, count=96, max_area=.0025, level=0, refine=0, save_vectors=False, mesh_path=None):
    start = time.time()
    if mesh_path:
        old = np.load(mesh_path)
        mesh = MeshTri(old['p'], old['t'])
        _, _, info = geometry(c)
        info['parent_mesh'] = str(mesh_path)
    else:
        mesh, info = polygon_mesh(c, max_area, level)
    for _ in range(refine):
        mesh = mesh.refined()
    basis = Basis(mesh, ElementTriP2(), intorder=4)
    boundary = basis.get_dofs().all()
    interior = np.setdiff1d(np.arange(basis.N), boundary)
    Kfull, Mfull = asm(laplace, basis), asm(mass, basis)
    K = Kfull[interior][:,interior].tocsc()
    M = Mfull[interior][:,interior].tocsc()
    count = min(count, K.shape[0]-2)
    vals, vecs = eigsh(K, M=M, k=count, sigma=0., which='LM', tol=2e-10,
                       ncv=min(K.shape[0], max(2*count+1, 30)),
                       v0=np.random.default_rng(1701).normal(size=K.shape[0]))
    order = np.argsort(vals)
    vals, vecs = vals[order], vecs[:,order]
    ranks = np.arange(1, count+1)
    ratios = info['area_fraction'] * vals / (4*ranks)
    best = int(np.argmin(ratios[2:])) + 2
    residual = K@vecs - (M@vecs)*vals
    relative = np.linalg.norm(residual, axis=0) / (np.linalg.norm(K@vecs, axis=0)+np.linalg.norm((M@vecs)*vals, axis=0))
    gram_error = np.max(abs(vecs.T@(M@vecs)-np.eye(count)))
    assert min(vals)>0 and np.max(relative) < 1e-7 and gram_error < 1e-6
    outdir = Path(outdir); outdir.mkdir(parents=True, exist_ok=True)
    artifact = outdir / f'{tag}.npz'
    arrays = {'p':mesh.p,'t':mesh.t,'eigenvalues':vals,'ratios':ratios,'relative_residuals':relative,'interior':interior}
    if save_vectors:
        arrays['eigenvectors'] = vecs
    np.savez_compressed(artifact, **arrays)
    result = {'id':c['id'], 'tag':tag, 'geometry':c, **info,
              'requested_count':count, 'dofs':basis.N, 'free_dofs':len(interior),
              'triangles':mesh.t.shape[1], 'max_area':max_area, 'boundary_level':level,
              'uniform_mesh_refinements':refine, 'best_rank':best+1,
              'best_ratio':float(ratios[best]), 'best_eigenvalue':float(vals[best]),
              'best_count_defect':float((ratios[best]-1)*(best+1)),
              'max_relative_residual':float(max(relative)), 'mass_gram_error':float(gram_error),
              'elapsed_seconds':time.time()-start, 'artifact':str(artifact),
              'eigenvalues':vals.tolist(), 'ratios':ratios.tolist()}
    return result


def disk_spectrum(count):
    roots=[]
    for m in range(int(3*math.sqrt(count))+15):
        for z in jn_zeros(m, int(math.sqrt(count))+12):
            roots.extend([z*z]*(1 if m==0 else 2))
    return np.sort(roots)[:count]


def run(args):
    out = Path(args.output)
    out.mkdir(parents=True,exist_ok=True)
    if args.mode=='control':
        candidates=[{'id':'disk','centers':[],'radii':[]}]
    else:
        raw=json.loads(Path(args.input).read_text())
        candidates=raw.get('candidates',raw.get('configurations')) if isinstance(raw,dict) else raw
        if args.ids:
            wanted=set(args.ids.split(',')); candidates=[c for c in candidates if c['id'] in wanted]
        if args.limit: candidates=candidates[:args.limit]
    env={'python':platform.python_version(),'numpy':np.__version__,'scipy':scipy.__version__,
         'skfem':skfem.__version__,'triangle':triangle.__version__,'arguments':vars(args)}
    (out/f'{args.prefix}_environment.json').write_text(json.dumps(env,indent=2))
    receipt=out/f'{args.prefix}_results.jsonl'
    for index,c in enumerate(candidates):
        tag=f'{args.prefix}_{index:04d}_{c["id"]}'
        try:
            requested_area=args.area*(1-np.dot(c['radii'],c['radii'])) if args.relative_area else args.area
            result=solve(c,out,tag,args.count,requested_area,args.level,args.refine,args.save_vectors,args.mesh)
            if c['id']=='disk':
                true=disk_spectrum(args.count)
                err=np.asarray(result['eigenvalues'])/true-1
                result['disk_relative_error_min']=float(min(err))
                result['disk_relative_error_max']=float(max(err))
                assert min(err)>-1e-8
            short={k:result[k] for k in ['id','holes','perimeter_ratio','best_rank','best_ratio','elapsed_seconds','free_dofs']}
        except Exception as e:
            result={'id':c['id'],'geometry':c,'error':repr(e)}
            short=result
        with receipt.open('a') as f: f.write(json.dumps(result,default=lambda x:x.item())+'\n')
        print(json.dumps(short,default=lambda x:x.item()),flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--mode',choices=['control','search'],default='search')
    p.add_argument('--input'); p.add_argument('--output',required=True)
    p.add_argument('--prefix',default='run');p.add_argument('--ids')
    p.add_argument('--count',type=int,default=96);p.add_argument('--area',type=float,default=.0025)
    p.add_argument('--relative-area',action='store_true',help='multiply mesh-area cap by remaining circular area fraction')
    p.add_argument('--level',type=int,default=0);p.add_argument('--refine',type=int,default=0)
    p.add_argument('--mesh');p.add_argument('--limit',type=int);p.add_argument('--save-vectors',action='store_true')
    run(p.parse_args())
