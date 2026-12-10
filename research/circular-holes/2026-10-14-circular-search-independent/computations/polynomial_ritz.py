#!/usr/bin/env python3
"""Conforming polynomial Ritz search on disk domains with circular holes.

Every trial function is w times a real Zernike polynomial, where w is the
product of all circle boundary defining polynomials.  Circle quadrature
integrates the resulting polynomial Gram integrands exactly in exact
arithmetic; floating output is diagnostic, not an interval certificate.
"""
import argparse
import json
import math
import time
from pathlib import Path

import numpy as np
from scipy.linalg import eigh
from scipy.special import eval_jacobi, jn_zeros


def circle_rule(center, radius, degree, extra=0):
    """Exact through total polynomial degree 'degree' in exact arithmetic."""
    q = (degree + 3) // 2 + extra
    nt = degree + 3 + 2 * extra
    z, v = np.polynomial.legendre.leggauss(q)
    r, wr = (z + 1) / 2, v / 2
    theta = 2 * np.pi * np.arange(nt) / nt
    xx = center[0] + radius * (r[:, None] * np.cos(theta))
    yy = center[1] + radius * (r[:, None] * np.sin(theta))
    ww = np.broadcast_to((radius**2 * wr * r * 2*np.pi/nt)[:, None], xx.shape)
    return xx.ravel(), yy.ravel(), ww.ravel()


def zernike(x, y, degree):
    rr = np.hypot(x, y)
    theta = np.arctan2(y, x)
    cs, sn = np.cos(theta), np.sin(theta)
    invr = 1 / np.maximum(rr, 1e-100)
    t = 2 * rr * rr - 1
    vals, dxs, dys = [], [], []
    for n in range(degree + 1):
        for m in range(n % 2, n + 1, 2):
            ell = (n-m)//2
            pp = eval_jacobi(ell, 0, m, t)
            rad = rr**m * pp
            drad = m * rr**max(m-1, 0) * pp if m else np.zeros_like(rr)
            if ell:
                drad += 2*(ell+m+1)*rr**(m+1)*eval_jacobi(ell-1, 1, m+1, t)
            norm = np.sqrt((n+1)*(2 if m else 1)/np.pi)
            for trig in range(2 if m else 1):
                if trig == 0:
                    ang, dang = np.cos(m*theta), -m*np.sin(m*theta)
                else:
                    ang, dang = np.sin(m*theta), m*np.cos(m*theta)
                vals.append(norm*rad*ang)
                dxs.append(norm*(cs*drad*ang-sn*invr*rad*dang))
                dys.append(norm*(sn*drad*ang+cs*invr*rad*dang))
    return np.array(vals).T, np.array(dxs).T, np.array(dys).T


def boundary_factor(x, y, holes):
    f, fx, fy = 1-x*x-y*y, -2*x, -2*y
    for cx, cy, r in holes:
        h, hx, hy = (x-cx)**2+(y-cy)**2-r*r, 2*(x-cx), 2*(y-cy)
        fx, fy, f = fx*h+f*hx, fy*h+f*hy, f*h
    return f, fx, fy


def valid(holes):
    for i, (x,y,r) in enumerate(holes):
        if r <= 0 or np.hypot(x,y)+r >= 1:
            return False
        for u,v,s in holes[:i]:
            if np.hypot(x-u,y-v) <= r+s:
                return False
    return True


def assemble(holes, degree, extra=0):
    if not valid(holes) and holes:
        raise ValueError('Invalid geometry')
    integrand_degree = 2*degree+4*(len(holes)+1)
    dim = (degree+1)*(degree+2)//2
    mass, stiff = np.zeros((dim,dim)), np.zeros((dim,dim))
    for sign, cx, cy, radius in [(1,0,0,1)] + [(-1,*h) for h in holes]:
        x,y,weights = circle_rule((cx,cy),radius,integrand_degree,extra)
        p,px,py = zernike(x,y,degree)
        w,wx,wy = boundary_factor(x,y,holes)
        f = w[:,None]*p
        fx = wx[:,None]*p+w[:,None]*px
        fy = wy[:,None]*p+w[:,None]*py
        mass += sign*(f.T@(weights[:,None]*f))
        stiff += sign*(fx.T@(weights[:,None]*fx)+fy.T@(weights[:,None]*fy))
    return (mass+mass.T)/2, (stiff+stiff.T)/2


def spectrum(holes, degree=14, extra=0, mass_cutoff=1e-10, max_rank=60):
    start = time.time()
    mass, stiff = assemble(holes,degree,extra)
    diag = np.diag(mass)
    if np.min(diag) <= 0:
        raise ValueError('Nonpositive diagonal mass due to cancellation')
    scale = 1/np.sqrt(diag)
    mass = scale[:,None]*mass*scale[None,:]
    stiff = scale[:,None]*stiff*scale[None,:]
    mu, basis = eigh(mass)
    keep = mu > mass_cutoff*mu[-1]
    trans = basis[:,keep]/np.sqrt(mu[keep])[None,:]
    whitened = trans.T@stiff@trans
    vals = eigh((whitened+whitened.T)/2, eigvals_only=True)
    vals = vals[:max_rank]
    area_pi = 1-sum(h[2]**2 for h in holes)
    ranks = np.arange(1,len(vals)+1)
    ratio = area_pi*vals/(4*ranks)
    best = int(np.argmin(ratio))
    return dict(holes=[list(h) for h in holes], degree=degree, extra_quadrature=extra,
                area_over_pi=area_pi, perimeter_holes=2*np.pi*sum(h[2] for h in holes),
                basis_dimension=len(mu), retained_dimension=int(sum(keep)),
                mass_smallest=float(mu[0]), mass_largest=float(mu[-1]), mass_cutoff=mass_cutoff,
                eigenvalues=vals.tolist(), ratios=ratio.tolist(),
                best_rank=best+1, best_ratio=float(ratio[best]),
                best_eigenvalue=float(vals[best]), seconds=time.time()-start)


def make_geometries(seed=141026):
    rng = np.random.default_rng(seed)
    cases = [('disk',[])]
    for r in [.30,.50,.65,.78,.88]:
        for eccentricity in [0,.35,.70,.94]:
            cases.append((f'ecc_r{r}_e{eccentricity}',[(eccentricity*(1-r),0,r)]))
    # Unequal collinear pairs, including small mutual and outer gaps.
    for r,s in [(.44,.44),(.54,.34),(.64,.24),(.74,.14),(.40,.40),(.50,.28)]:
        for gap in [.005,.035,.09]:
            separation=r+s+gap
            for shift in [0,.035]:
                holes=[(-separation/2+shift,0,r),(separation/2+shift,0,s)]
                # A weighted shift accommodates large unequal holes.
                holes=[(-s-gap/2+shift,0,r),(r+gap/2+shift,0,s)]
                if valid(holes):
                    cases.append((f'pair_{r}_{s}_{gap}_{shift}',holes))
    # Rings have substantially greater total hole perimeter than one hole.
    for m in [3,4,5,6]:
        theta=2*np.pi*np.arange(m)/m
        for radial_fraction in [.90,.98]:
            ring_radius=1/(1+np.sin(np.pi/m))
            r=radial_fraction*ring_radius*np.sin(np.pi/m)
            holes=[(ring_radius*np.cos(t),ring_radius*np.sin(t),r) for t in theta]
            cases.append((f'ring_{m}_{radial_fraction}',holes))
            # Unequal radii and centers break spectral degeneracies.
            unequal=[]
            for j,(x,y,s) in enumerate(holes):
                factor=.74+.23*rng.random()
                unequal.append((x,y,s*factor))
            if valid(unequal):
                cases.append((f'perturbed_ring_{m}_{radial_fraction}',unequal))
    # Boundary crowded random configurations with a prescribed perimeter bias.
    accepted=0
    for attempt in range(10000):
        m=int(rng.integers(3,7))
        angles=np.sort(rng.uniform(0,2*np.pi,m))
        radii=rng.uniform(.13,.38,m)
        dist=1-radii-rng.uniform(.006,.12,m)
        holes=[(d*np.cos(t),d*np.sin(t),r) for d,t,r in zip(dist,angles,radii)]
        if valid(holes) and sum(radii)>1.05:
            cases.append((f'random_{accepted}',holes))
            accepted+=1
            if accepted>=24:
                break
    return cases


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('--degree',type=int,default=14)
    parser.add_argument('--max-rank',type=int,default=50)
    parser.add_argument('--output',type=Path,required=True)
    parser.add_argument('--limit',type=int)
    parser.add_argument('--refine',type=Path)
    parser.add_argument('--screen-json',type=Path)
    parser.add_argument('--extra-quadrature',type=int,default=0)
    args=parser.parse_args()
    screen={}
    if args.screen_json:
        screen={row['id']:row for row in json.loads(args.screen_json.read_text())['configurations']
                if len(row['radii'])<=2 and row['screen_candidates']}
        cases=[(name,[(float(c[0]),float(c[1]),float(r)) for c,r in zip(row['centers'],row['radii'])])
               for name,row in screen.items()]
        if args.limit:
            cases=cases[:args.limit]
    elif args.refine:
        old=json.loads(args.refine.read_text())
        rows=old['results']
        rows=sorted(rows,key=lambda z:z['best_ratio'])[:args.limit or 8]
        cases=[(r['name'],r['holes']) for r in rows]
    else:
        cases=make_geometries()
        if args.limit:
            cases=cases[:args.limit]
    results=[]
    for name,holes in cases:
        row=spectrum(holes,args.degree,args.extra_quadrature,max_rank=args.max_rank)
        row['name']=name
        if name in screen:
            row['screen_counts']=[]
            for window in screen[name]['screen_candidates']:
                energy=window['energy']
                if energy > row['eigenvalues'][-1]:
                    continue
                count=int(np.searchsorted(row['eigenvalues'],energy,side='right'))
                row['screen_counts'].append(dict(energy=energy,H=window['H'],trial_count=count,
                    trial_surplus=count-row['area_over_pi']*energy/4,
                    J_upper=window['max_count']-count))
        results.append(row)
        print(f"{name}: P_h={row['perimeter_holes']:.4f}, rank={row['best_rank']}, ratio={row['best_ratio']:.9f}, retained={row['retained_dimension']}, seconds={row['seconds']:.2f}",flush=True)
        args.output.write_text(json.dumps(dict(status='floating diagnostic; no rigorous certification',
             method='conforming circle-factor polynomial Ritz; exact-degree quadrature in exact arithmetic',results=results),indent=2)+'\n')


if __name__=='__main__':
    main()
