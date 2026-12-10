#!/usr/bin/env python3
"""Exact checks for the 2026-10-21 Polya 99% reduction addendum.

Standard library only. Acceptance uses integers and Fraction arithmetic.
Printed decimals and timings are diagnostic. This is a reduction verifier,
not a verifier of the entire remaining universal family.
"""
from fractions import Fraction as F
from itertools import combinations
from math import isqrt
from time import perf_counter
import heapq
import json

if not __debug__:
    raise RuntimeError("Run this checker without -O; exact assertions must be enabled.")

DIRS = ((1,0),(-1,0),(0,1),(0,-1),(1,-1),(-1,1))

def neighbors(v):
    x,y=v
    return {(x+dx,y+dy) for dx,dy in DIRS}

def energy(cells):
    return 19*len(cells)+6*sum(len(neighbors(v)-cells) for v in cells)

def plus(a,b):
    return a[0]+b[0], a[1]+b[1]

def maximal_hull(seed):
    """Exact width-two elimination for a nonempty connected mandatory seed.

    The secondary objective selects the largest minimum-cost superset.
    Correctness and one-ring locality are proved in the addendum.
    """
    seed=set(seed)
    assert seed
    seen={next(iter(seed))}
    frontier=list(seen)
    while frontier:
        v=frontier.pop()
        for w in neighbors(v)&seed-seen:
            seen.add(w); frontier.append(w)
    assert seen==seed, "This fast implementation requires a connected seed."
    ring=set().union(*(neighbors(v) for v in seed))-seed
    adj={v:neighbors(v)&ring for v in ring}
    unary={}
    for v in ring:
        p=len(neighbors(v)&seed)
        q=len(neighbors(v)-(seed|ring))
        unary[v]=[(0,0),(19+6*(q-p),-1)]
    pair={}
    for v in ring:
        for w in adj[v]:
            if v<w:
                pair[v,w]=[(6*abs(i-j),0) for i in (0,1) for j in (0,1)]
    def edge_score(v,x,w,y):
        if v<w:
            return pair[v,w][2*x+y]
        return pair[w,v][2*y+x]
    heap=[v for v in ring if len(adj[v])<=2]
    heapq.heapify(heap)
    records=[]
    constant=(0,0)
    while adj:
        while heap:
            v=heapq.heappop(heap)
            if v in adj and len(adj[v])<=2:
                break
        else:
            raise AssertionError("Outerplanar elimination invariant failed.")
        ns=sorted(adj[v])
        values=[]; choices=[]
        for mask in range(1<<len(ns)):
            bits=[(mask>>(len(ns)-1-j))&1 for j in range(len(ns))]
            candidates=[]
            for x in (0,1):
                value=unary[v][x]
                for w,y in zip(ns,bits):
                    value=plus(value,edge_score(v,x,w,y))
                candidates.append(value)
            x=min((0,1),key=lambda z:(candidates[z],z))
            values.append(candidates[x]); choices.append(x)
        records.append((v,ns,choices))
        for w in ns:
            del pair[min(v,w),max(v,w)]
            adj[w].remove(v)
        del adj[v]; del unary[v]
        if not ns:
            constant=plus(constant,values[0])
        elif len(ns)==1:
            w=ns[0]
            unary[w]=[plus(unary[w][j],values[j]) for j in (0,1)]
        else:
            w,z=ns
            old=pair.get((w,z),[(0,0)]*4)
            pair[w,z]=[plus(old[j],values[j]) for j in range(4)]
            adj[w].add(z); adj[z].add(w)
        for w in ns:
            if len(adj[w])<=2:
                heapq.heappush(heap,w)
    assigned={}
    for v,ns,choices in reversed(records):
        mask=0
        for w in ns:
            mask=2*mask+assigned[w]
        assigned[v]=choices[mask]
    result=seed|{v for v,x in assigned.items() if x}
    assert energy(result)==energy(seed)+constant[0]
    return result

def exhaustive_hull(seed,ambient):
    """Independent Gray-code enumeration of every ambient superset."""
    vertices=sorted(ambient)
    index={v:i for i,v in enumerate(vertices)}
    masks=[sum(1<<index[w] for w in neighbors(v)&ambient) for v in vertices]
    chosen=sum(1<<index[v] for v in seed)
    free=[index[v] for v in vertices if v not in seed]
    cost=energy(seed)
    best=(cost,-chosen.bit_count())
    best_mask=chosen
    gray_previous=0
    for n in range(1,1<<len(free)):
        gray=n^(n>>1)
        change=gray^gray_previous
        i=free[change.bit_length()-1]
        occupied_neighbors=(chosen&masks[i]).bit_count()
        if chosen&(1<<i):
            cost += -55+12*occupied_neighbors
        else:
            cost += 55-12*occupied_neighbors
        chosen ^= 1<<i
        candidate=(cost,-chosen.bit_count())
        if candidate<best:
            best,best_mask=candidate,chosen
        gray_previous=gray
    return {v for i,v in enumerate(vertices) if best_mask&(1<<i)}

def atan_interval(d,n):
    v=sum((F((-1)**j,(2*j+1)*d**(2*j+1)) for j in range(n)),F(0))
    nxt=F((-1)**n,(2*n+1)*d**(2*n+1))
    return min(v,v+nxt),max(v,v+nxt)

def square_count(side,pi_bound):
    radius2=F(side*side)/(pi_bound*pi_bound)
    top=isqrt(radius2.numerator//radius2.denominator)
    result=0
    for k in range(1,top+1):
        residual=radius2-k*k
        result+=isqrt(residual.numerator//residual.denominator)
    return result

def main():
    started=perf_counter()
    a,b=atan_interval(5,40)
    c,d=atan_interval(239,14)
    pl,pu=16*a-4*d,16*b-4*c
    assert F(3)<pl<pu<F(22,7)
    scale=10**60
    root=isqrt(3*scale*scale)
    sl,su=F(root,scale),F(root+1,scale)
    counts={}
    for side in (500,6363):
        lo,hi=square_count(side,pu),square_count(side,pl)
        assert lo==hi
        counts[side]=lo
    assert counts=={500:19740,6363:3219884}
    s=F(1,640)
    theta=F(29999,30000)
    c1=(3+F(36,19)*su)/pl
    c2=F(201,152)*su/pl
    assert c1<2 and c2<1
    hull_factor_upper=1+c1*s+c2*s*s
    assert hull_factor_upper<(1+s)**2
    a2=F(9,64)
    def coarse_cap(p):
        return (4*p*theta*counts[6363]*(1+4*s)+16*p*s*s)/a2 + 8*theta*counts[6363]/F(3,8)+16*s/F(3,8)+1
    cap_lo,cap_hi=coarse_cap(pl),coarse_cap(pu)
    assert cap_lo.numerator//cap_lo.denominator==358208837
    assert cap_hi.numerator//cap_hi.denominator==358208837
    rho_l,rho_u=F(9,19)*s*sl,F(9,19)*s*su
    area6_l,area6_u=9*sl*s*s,9*su*s*s
    area_lo=F(6363**2-8*500**2)-10**9*area6_u
    area_hi=F(6363**2-8*500**2)-10**9*area6_l
    perimeter=F(4*6363+8*4*500)+10**9*18*s
    phi_lo=area_lo+rho_l*perimeter
    phi_hi=area_hi+rho_u*perimeter
    count_upper=counts[6363]-8*counts[500]
    required_upper=4*pu*theta*count_upper
    assert phi_lo-required_upper>F(932726,100)
    assert phi_hi<4*pl*theta*counts[6363]
    # A closure-safe realization reserves a 2s exterior collar and first
    # expands the eight holes by 2s on every side. Together with raster
    # losses this costs less than 260 area; all non-micro perimeter credit
    # can be discarded at a cost below 54. The micro holes are stable.
    t=2*s
    collar_loss=4*6363*t-4*t*t+8*((500+2*t)**2-500**2)
    pre_perimeter=4*(6363-2*t)+32*(500+2*t)
    total_extra_loss=collar_loss+t*pre_perimeter+8*pu*t*t
    assert total_extra_loss<260
    assert rho_u*F(41452)<54
    assert phi_lo-314>F(38485500)
    H=sum((F(1,k) for k in range(1,2049)),F(0))
    H2=sum((F(1,k*k) for k in range(1,2049)),F(0))
    positivity=((F(44,7)*H+2*H2)/63
                +F(14062499,64*2049**2-1))
    assert positivity<F(231,250)
    gap=(1-F(231,250))/(F(231,250)+F(1,63))
    assert gap==F(1197,14803)
    delta=F(1,14062500)
    bulk=F(125003,125000)
    budget=theta*bulk/(1-delta)
    assert budget==F(11249894991,11249999200)<1
    ambient={(x,y) for x in range(-2,3) for y in range(-2,3)
             if max(abs(x),abs(y),abs(x+y))<=2}
    assert len(ambient)==19
    around=sorted(neighbors((0,0)))
    micro={(0,0)}|set(around[:-1])
    assert len(micro)==6 and sum(len(neighbors(v)-micro) for v in micro)==18
    # Keeping this missing component maximizes its deficit. Therefore
    # every nonempty filling increases the hull objective.
    verts=sorted(micro)
    for mask in range((1<<6)-1):
        rem={v for i,v in enumerate(verts) if mask&(1<<i)}
        defect=19*len(rem)-6*sum(len(neighbors(v)-rem) for v in rem)
        assert defect<6
    seeds=[{(0,0)}|set(c) for c in list(combinations(around,3))[:16]]
    for seed in seeds:
        hull=maximal_hull(seed)
        assert hull==exhaustive_hull(seed,ambient)
        assert hull==maximal_hull(hull)
        assert hull<=seed|set().union(*(neighbors(v) for v in seed))
    print(json.dumps({
        "scope":"Exact reduction checks; not the full universal99 verifier",
        "square_counts":counts,
        "complement_upper_count":count_upper,
        "billion_hole_area_lower":float(area_lo),
        "billion_hole_perimeter":str(perimeter),
        "billion_hole_Phi_lower":float(phi_lo),
        "required_budget_upper":float(required_upper),
        "certified_margin_lower":float(phi_lo-required_upper),
        "hull_geometry_factor_upper":float(hull_factor_upper),
        "coarse_support_cap":358208837,
        "closure_safe_billion_hole_budget_lower":38485500,
        "cell_positivity_constant_upper":float(positivity),
        "punctured_cell_eigenvalue_lower":"16000/14803",
        "bulk_area_budget_ratio":str(budget),
        "remaining_margin_ppm":float((1-budget)*10**6),
        "integer_hull_exhaustive_comparisons":len(seeds),
        "ambient_cells_per_comparison":len(ambient),
        "acceptance_arithmetic":"integers and fractions.Fraction",
        "elapsed_seconds":perf_counter()-started
    },indent=2))

if __name__=="__main__":
    main()

