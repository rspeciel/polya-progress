#!/usr/bin/env python3
"""Finite diagnostic Bessel screens and feasible circular-hole search seeds.

All disk counts are closed counts. Floating Bessel roots are not interval
certificates. Centers play no role in the necessary radius-energy screen;
they are retained for subsequent bounded-domain spectral computations.
"""
import argparse
import json
import math
from pathlib import Path

import numpy as np
from scipy.special import jn_zeros


def disk_spectrum(emax):
    cutoff = math.sqrt(emax)
    radial = int(cutoff / math.pi) + 3
    roots = []
    for angular in range(int(cutoff) + 2):
        z = jn_zeros(angular, radial)
        if z[0] > cutoff:
            break
        for x in z[z <= cutoff]:
            roots.extend([float(x * x)] * (1 if angular == 0 else 2))
    return np.sort(np.array(roots))


def check_geometry(centers, radii):
    c, r = np.asarray(centers, dtype=float), np.asarray(radii, dtype=float)
    boundary = 1 - np.linalg.norm(c, axis=1) - r
    gaps = [float(np.linalg.norm(c[i] - c[j]) - r[i] - r[j])
            for i in range(len(r)) for j in range(i)]
    return dict(min_boundary_gap=float(boundary.min()),
                min_pair_gap=min(gaps) if gaps else None,
                feasible=bool(np.all(r > 0) and boundary.min() > 1e-8
                              and (not gaps or min(gaps) > 1e-8)))


def configurations():
    rows = []
    def add(name, family, centers, radii):
        geom = check_geometry(centers, radii)
        if not geom['feasible']:
            return
        r = list(map(float, radii))
        rows.append(dict(id=name, family=family,
                         centers=np.asarray(centers).tolist(), radii=r,
                         sum_r=sum(r), inner_perimeter=2 * math.pi * sum(r),
                         area_fraction=1 - sum(x*x for x in r), **geom))
    for radius in [.12, .22, .32, .42, .52, .62, .72, .82, .9]:
        for displacement in [0, .25, .55, .8, .96]:
            d = displacement*(1-radius)
            add(f'one_r{radius:.2f}_e{displacement:.2f}', 'eccentric',
                [[d, 0]], [radius])
    for total in [.45, .65, .8, .9, .97]:
        for ratio in [.18, .3, .42, .5]:
            r1, r2 = total*ratio, total*(1-ratio)
            for gap_fraction in [.06, .35, .8]:
                gap = gap_fraction*2*(1-total)
                base = np.array([[-r2-gap/2,0], [r1+gap/2,0]])
                ycap = min(math.sqrt((1-r)**2-c[0]**2)
                           for c,r in zip(base,[r1,r2]))
                for yf in [0,.7,.95]:
                    cc = base+np.array([0,yf*ycap])
                    add(f'two_s{total:.2f}_q{ratio:.2f}_g{gap_fraction:.2f}_y{yf:.2f}',
                        'two_unequal',cc,[r1,r2])
    for n in [3,4,5,6,8,10,12]:
        sine = math.sin(math.pi/n)
        rmax = sine/(1+sine)
        theta = np.arange(n)*2*math.pi/n
        unit = np.c_[np.cos(theta),np.sin(theta)]
        for fraction in [.55,.75,.9,.98]:
            r = fraction*rmax
            qmin, qmax = r/sine, 1-r
            for outward in [.15,.65,.95]:
                q = qmin+outward*(qmax-qmin)
                centers = q*unit
                for asymmetry in [0,.12,.28]:
                    radii = r*(1-asymmetry*(1+np.cos(theta+.37))/2)
                    add(f'ring{n}_f{fraction:.2f}_o{outward:.2f}_a{asymmetry:.2f}',
                        'ring' if asymmetry==0 else 'unequal_ring',centers,radii)
    for n in [3,4,5,6,8,10,12,16]:
        sine = math.sin(math.pi/n)
        theta = np.arange(n)*2*math.pi/n
        for scale in [.7,.85,.95,.99]:
            r = scale*sine/(1+sine)
            q = (r/sine+1-r)/2
            for core_fraction in [.45,.75,.95]:
                central = (q-r)*core_fraction
                for asymmetry in [0,.2]:
                    radii = r*(1-asymmetry*(1+np.cos(theta+.37))/2)
                    centers = np.vstack([[0,0], q*np.c_[np.cos(theta),np.sin(theta)]])
                    add(f'core_ring{n}_s{scale:.2f}_c{core_fraction:.2f}_a{asymmetry:.2f}',
                        'core_ring', centers, [central]+radii.tolist())
    # Hexagonal clusters give many holes with large perimeter and substantial
    # area; they also differ from one-dimensional rings of obstacles.
    for levels in [1,2,3]:
        axial = [(i,j) for i in range(-levels,levels+1)
                 for j in range(-levels,levels+1) if abs(i+j)<=levels]
        centers0 = np.array([[i+j/2,math.sqrt(3)*j/2] for i,j in axial])
        normmax = np.linalg.norm(centers0,axis=1).max()
        for contact in [.72,.9,.98]:
            spacing = .99/(normmax+contact/2)
            base_r = contact*spacing/2
            for asymmetry in [0,.15,.3]:
                radii = base_r*(1-asymmetry*(1+np.sin(np.arange(len(axial))*1.618))/2)
                add(f'hex_l{levels}_p{contact:.2f}_a{asymmetry:.2f}',
                    'hexagonal',centers0*spacing,radii)
    # Fixed-seed irregular feasible configurations; every circle is introduced
    # with clearance, then all radii grow together to 97% of the first contact.
    rng = np.random.default_rng(20261014)
    for n in [3,4,6,8,12,20]:
        for trial in range(16):
            centers=[]; radii=[]
            for j in range(n):
                best=None
                for _ in range(350):
                    angle=rng.uniform(0,2*math.pi)
                    rho=math.sqrt(rng.uniform(0,.98**2))
                    c=np.array([rho*math.cos(angle),rho*math.sin(angle)])
                    cap=1-rho
                    if centers:
                        cap=min(cap,min(np.linalg.norm(c-np.asarray(cc))-rr
                                        for cc,rr in zip(centers,radii)))
                    if best is None or cap>best[0]: best=(cap,c)
                if best[0]<=1e-4: break
                cap,c=best
                radii.append(cap*rng.uniform(.58,.85));centers.append(c.tolist())
            if len(radii)!=n: continue
            rr=np.array(radii); cc=np.array(centers)
            mult=min((1-np.linalg.norm(cc,axis=1))/rr)
            for i in range(n):
                for j in range(i):
                    mult=min(mult,np.linalg.norm(cc[i]-cc[j])/(rr[i]+rr[j]))
            rr*=.97*mult
            add(f'irregular{n}_t{trial:02d}','irregular',cc,rr)
    return rows


def screen(configs, spectrum, emax):
    energies=np.unique(spectrum)
    # Step very slightly to the right so equal disk doublets are counted alike.
    energies=energies*(1+1e-11)
    energies=energies[energies<=emax]
    outer=np.searchsorted(spectrum,energies,side='right')
    for row in configs:
        r=np.array(row['radii'])
        hole_counts=np.searchsorted(spectrum,r[:,None]**2*energies,side='right').sum(axis=0)
        maxcount=outer-hole_counts
        weyl=row['area_fraction']*energies/4
        h=maxcount-weyl
        row['positive_screen_windows']=int(np.sum(h>1e-9))
        row['max_screen_H']=float(h.max())
        row['max_screen_H_below_800']=float(h[energies<=800].max())
        # Keep low-energy seeds, strongest low/medium/high-energy budgets,
        # and seeds grouped by approximate full-domain counting rank.
        inds=set(np.flatnonzero(h>1e-9)[:4].tolist())
        for low,high in [(0,80),(80,200),(200,500),(500,1000),(1000,2000),(2000,emax+1)]:
            ix=np.flatnonzero((energies>=low)&(energies<high)&(h>1e-9))
            if len(ix): inds.add(int(ix[np.argmax(h[ix])]))
        row['screen_candidates']=[dict(energy=float(energies[i]),H=float(h[i]),
                max_count=int(maxcount[i]),first_violating_count=int(math.floor(weyl[i])+1),
                outer_count=int(outer[i]),hole_counts=int(hole_counts[i]),
                weyl_count=float(weyl[i])) for i in sorted(inds)]
    return configs,energies,outer


def select(configs):
    # Keep useful geometric diversity rather than ranking only the high-energy
    # necessary budget, which grows with large perimeter but ignores loss J.
    selected=[]
    groups={}
    for row in configs:
        key=(row['family'],len(row['radii']))
        groups.setdefault(key,[]).append(row)
    for key,rows in sorted(groups.items()):
        if key[0]=='eccentric':
            rows=[r for r in rows if r['centers'][0][0]>0]
        good=[r for r in rows if r['positive_screen_windows']]
        # Favor high perimeter and retain moderate removed area; area nearly
        # zero is a thin-corridor test, not automatically a plausible witness.
        moderate=[r for r in good if .2<r['area_fraction']<.85]
        use=moderate or good
        rank=sorted(use,key=lambda r:(r['sum_r'],r['max_screen_H_below_800']),reverse=True)
        if rank: selected.append(rank[0])
        if len(rank)>1:
            candidate=max(rank[1:],key=lambda r:r['max_screen_H_below_800'])
            selected.append(candidate)
    # Include the full eccentric grid: modest enough for an initial survey.
    # Root can subsample here without inventing unavailable geometry.
    lookup={r['id']:r for r in selected}
    return list(lookup.values())


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('--emax',type=float,default=6000)
    parser.add_argument('--out',type=Path,default=Path(__file__).parent)
    args=parser.parse_args()
    spectrum=disk_spectrum(args.emax)
    configs,energies,outer=screen(configurations(),spectrum,args.emax)
    selected=select(configs)
    payload=dict(status='diagnostic necessary screen only; no perforated-domain spectra',
                 seed=20261014,emax=args.emax,disk_eigenvalues=len(spectrum),
                 distinct_outer_windows=len(energies),configurations=configs)
    (args.out/'candidate_configurations.json').write_text(json.dumps(payload,indent=2)+'\n')
    (args.out/'selected_configurations.json').write_text(json.dumps(selected,indent=2)+'\n')
    (args.out/'disk_spectrum.json').write_text(json.dumps(spectrum.tolist(),indent=2)+'\n')
    summary=dict(configurations=len(configs),selected=len(selected),
                 positive_screen_configurations=sum(bool(r['positive_screen_windows']) for r in configs),
                 sum_r_gt_one=sum(r['sum_r']>1 for r in configs),
                 sum_r_range=[min(r['sum_r'] for r in configs),max(r['sum_r'] for r in configs)],
                 area_fraction_range=[min(r['area_fraction'] for r in configs),max(r['area_fraction'] for r in configs)],
                 holes_range=[min(len(r['radii']) for r in configs),max(len(r['radii']) for r in configs)],
                 max_H=max(r['max_screen_H'] for r in configs),
                 groups={str(key):sum((r['family'],len(r['radii']))==key for r in configs)
                         for key in sorted(set((r['family'],len(r['radii'])) for r in configs))})
    (args.out/'screen_summary.json').write_text(json.dumps(summary,indent=2)+'\n')
    print(json.dumps(summary,indent=2))


if __name__=='__main__':
    main()
