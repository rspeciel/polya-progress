#!/usr/bin/env python3
"""Lower filling fractions and perturbed high-perimeter hexagonal seeds."""
import argparse
import json
import math
from pathlib import Path
import numpy as np
from screen import check_geometry, disk_spectrum, screen


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('--out',type=Path,default=Path(__file__).parent)
    args=parser.parse_args()
    rng=np.random.default_rng(2026101402)
    rows=[]
    for level in [1,2,3]:
        axial=[(i,j) for i in range(-level,level+1)
               for j in range(-level,level+1) if abs(i+j)<=level]
        scale=2/(2*level+1)
        centers0=scale*np.array([[i+j/2,math.sqrt(3)*j/2] for i,j in axial])
        for filling in [.35,.5,.65,.8,.95]:
            for asymmetry in [0,.2,.35]:
                radii=filling/(2*level+1)*(1-asymmetry*rng.random(len(axial)))
                for perturb in [0,.2]:
                    centers=centers0.copy()
                    if perturb:
                        clearance=(1-filling)/(2*level+1)
                        theta=rng.random(len(axial))*2*math.pi
                        centers+=perturb*clearance*np.c_[np.cos(theta),np.sin(theta)]
                    geom=check_geometry(centers,radii)
                    assert geom['feasible']
                    rows.append(dict(id=f'hex_fixed_l{level}_f{filling:.2f}_a{asymmetry:.2f}_p{perturb:.2f}',
                        family='hex_fixed',centers=centers.tolist(),radii=radii.tolist(),
                        sum_r=float(sum(radii)),inner_perimeter=float(2*math.pi*sum(radii)),
                        area_fraction=float(1-sum(radii*radii)),**geom))
    spectrum=disk_spectrum(6000)
    rows,_,_=screen(rows,spectrum,6000)
    out=args.out/'hex_supplement.json'
    out.write_text(json.dumps(rows,indent=2)+'\n')
    print(json.dumps(dict(configurations=len(rows),
        high_perimeter=sum(r['sum_r']>1 for r in rows),
        positive_screen=sum(bool(r['positive_screen_windows']) for r in rows),
        max_sum_r=max(r['sum_r'] for r in rows)),indent=2))


if __name__=='__main__': main()
