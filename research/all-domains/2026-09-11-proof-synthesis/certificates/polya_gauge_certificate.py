#!/usr/bin/env python3
"""Exact scalar certificate for a gauge-frame Dirichlet counting bound.

Uses only Python's standard library and integer arithmetic for all accepted
inequalities. This is NOT a proof of Polya's conjecture. The accompanying
note proves that this certificate implies N(E) <= C |Omega| E/(4*pi), where
C=2096755931/1500000000 < 7/5.

The program verifies a piecewise-polynomial inequality on [0,3] x [0,1]
by nonnegative homogeneous Bernstein coefficients on rational triangles.
Adaptive subdivision is finite and completely checked. No sampled value,
floating inverse, external solver, or unvalidated error estimate is used.
"""
from __future__ import annotations
from collections import Counter
from fractions import Fraction
from math import lcm

DEN = 100_000_000
DEGREE = 7
V = (156455968,143627992,137896336,125879227,109609794,90068339,
     65735170,33306587,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0)
W = (0,0,0,0,0,0,0,0,0,177948,2667213,5624681,9137038,12985950,
     16929381,20947274,25182914,30912402,35492667,30331489,25103204,
     19873310,14726944,9703388,4838518,143369,0,0,0,0,0)
ETA = (22513352,-3355561,60523274)


def mul2(a, b):
    out = {}
    for (i,j), x in a.items():
        for (k,l), y in b.items():
            key=(i+k,j+l)
            out[key]=out.get(key,0)+x*y
    return {k:v for k,v in out.items() if v}


def pow2(a, n):
    ans={(0,0):1}
    for _ in range(n): ans=mul2(ans,a)
    return ans


def add2(out, a, scale=1):
    for key,value in a.items(): out[key]=out.get(key,0)+scale*value


def piece(data, numerator, denominator):
    """Return integer A,B for DEN*f(x)=A*x+B in the indicated interval."""
    i=(10*numerator)//denominator
    if i<0 or i>=30: return (0,0)
    return (10*(data[i+1]-data[i]), (i+1)*data[i]-i*data[i+1])


def local_polynomial(vertices, den):
    """Integer coefficients of DEN times the required polynomial in q,s."""
    cq=sum(v[0] for v in vertices)
    cs=sum(v[1] for v in vertices)
    av,bv=piece(V,cq,3*den)
    ap,bp=piece(W,cq+cs,3*den)
    sign=1 if cq>=cs else -1
    am,bm=piece(W,abs(cq-cs),3*den)
    plus={(1,0):1,(0,1):1}
    minus={(1,0):sign,(0,1):-sign}
    out={(2,2):2*av,(1,2):2*bv-2*DEN}
    add2(out,pow2(plus,4),ap)
    add2(out,pow2(plus,3),bp)
    add2(out,pow2(minus,4),am)
    add2(out,pow2(minus,3),bm)
    # -2 q eta(s) s^2 + 2 eta(s) q^3.
    for j,e in zip((0,2,4),ETA):
        out[(1,j+2)]=out.get((1,j+2),0)-2*e
        out[(3,j)]=out.get((3,j),0)+2*e
    return {k:v for k,v in out.items() if v}


def mul3(a, b):
    out={}
    for (i,j,k),x in a.items():
        for (l,m,n),y in b.items():
            key=(i+l,j+m,k+n)
            out[key]=out.get(key,0)+x*y
    return {k:v for k,v in out.items() if v}


def linpowers(v):
    """Powers 0,...,7 of v[0]*u+v[1]*v+v[2]*w."""
    linear={(1,0,0):v[0],(0,1,0):v[1],(0,0,1):v[2]}
    linear={k:x for k,x in linear.items() if x}
    ans=[{(0,0,0):1}]
    for _ in range(DEGREE): ans.append(mul3(ans[-1],linear))
    return ans


SUMPOW=linpowers((1,1,1))


def bernstein_numerators(poly, vertices, den):
    """Coefficients of den^7 P(Q/den,S/den), homogenized to degree 7.

    Dividing these coefficients by positive multinomial coefficients gives
    the degree-7 Bernstein coefficients, up to a positive common factor.
    Their signs therefore certify P >= 0 on the entire triangle.
    """
    qp=linpowers(tuple(v[0] for v in vertices))
    sp=linpowers(tuple(v[1] for v in vertices))
    out={}
    for (a,b),c in poly.items():
        h=DEGREE-a-b
        term=mul3(mul3(qp[a],sp[b]),SUMPOW[h])
        scale=c*den**h
        for key,value in term.items(): out[key]=out.get(key,0)+scale*value
    return out


def subdivide(vertices, den):
    a,b,c=vertices
    aa=tuple(2*x for x in a);bb=tuple(2*x for x in b);cc=tuple(2*x for x in c)
    ab=tuple(x+y for x,y in zip(a,b))
    ac=tuple(x+y for x,y in zip(a,c))
    bc=tuple(x+y for x,y in zip(b,c))
    return [((aa,ab,ac),2*den),((ab,bb,bc),2*den),
            ((ac,bc,cc),2*den),((ab,bc,ac),2*den)]


def main():
    if not __debug__:
        raise RuntimeError('Run this verifier without Python optimization flags.')
    if len(V)!=31 or len(W)!=31 or any(x<0 for x in V+W):
        raise AssertionError('Invalid nonnegative spline data')
    # For 0<=s<=1: eta(s)>1/8. This handles every q>=3.
    if min(ETA[0],ETA[0]+ETA[1])*8<=DEN or ETA[2]<0:
        raise AssertionError('Tail condition failed')
    cost=Fraction(sum((3*i+1)*(V[i]+W[i])+(3*i+2)*(V[i+1]+W[i+1])
                      for i in range(30)),300*DEN)
    assert cost==Fraction(2096755931,1500000000)
    assert cost<Fraction(7,5)
    roots=[]
    # The grid width is 1/10. Both diagonals split each square into four
    # triangles, on which q,s,q+s and |q-s| meet no internal spline knot.
    # Coordinates below have denominator 20.
    for i in range(30):
        for j in range(10):
            a=(2*i,2*j);b=(2*i+2,2*j);c=(2*i+2,2*j+2);d=(2*i,2*j+2)
            m=(2*i+1,2*j+1)
            for tri in ((a,b,m),(b,c,m),(c,d,m),(d,a,m)):
                roots.append((tri,20,local_polynomial(tri,20),0))
    stack=list(roots)
    accepted=Counter(); inspected=0
    while stack:
        tri,den,poly,depth=stack.pop()
        inspected+=1
        coeff=bernstein_numerators(poly,tri,den)
        if min(coeff.values(),default=0)>=0:
            accepted[depth]+=1
        else:
            if depth>=12:
                raise AssertionError(('Uncertified triangle',tri,den,depth,
                                      min(coeff.values())))
            for child,cd in subdivide(tri,den):
                stack.append((child,cd,poly,depth+1))
    print('EXACT CERTIFICATE PASSED')
    print('C =',cost,'< 7/5')
    print('Root triangles:',len(roots))
    print('Inspected triangles:',inspected)
    print('Accepted triangles by subdivision depth:',dict(sorted(accepted.items())))
    print('All q>=3 handled by eta(s)>1/8 and nonnegativity.')
    print('No floating-point arithmetic was used for any certificate decision.')
    independent_interpolation_check(roots)

def invert_rational(matrix):
    """Exact Gauss-Jordan inverse. Used only for a fixed 36 by 36 matrix."""
    n=len(matrix)
    a=[[Fraction(x) for x in row]+[Fraction(int(i==j)) for j in range(n)]
       for i,row in enumerate(matrix)]
    for j in range(n):
        pivot=next(i for i in range(j,n) if a[i][j])
        a[j],a[pivot]=a[pivot],a[j]
        d=a[j][j]
        a[j]=[v/d for v in a[j]]
        for i in range(n):
            if i!=j and a[i][j]:
                d=a[i][j]
                a[i]=[x-d*y for x,y in zip(a[i],a[j])]
    return [row[n:] for row in a]


def direct_value(q, s, den):
    """Evaluate den^7*P(q/den,s/den) directly from the spline definitions.

    No local-polynomial expansion or barycentric substitution routine is used.
    """
    def spline_num(data, t):
        a,b=piece(data,t,den)
        return a*t+b*den
    plus=q+s;minus=abs(q-s)
    first=(2*s*s*q*spline_num(V,q)
           +plus**3*spline_num(W,plus)
           +minus**3*spline_num(W,minus))*den**3
    eta=ETA[0]*den**4+ETA[1]*s*s*den**2+ETA[2]*s**4
    return first-2*DEN*q*s*s*den**4-2*q*(s*s-q*q)*eta


def check_partition(vertices, den):
    """Check that no spline break or absolute-value corner crosses a triangle."""
    diffs=[q-s for q,s in vertices]
    assert min(diffs)>=0 or max(diffs)<=0
    sign=1 if min(diffs)>=0 else -1
    for values in ([q for q,s in vertices], [q+s for q,s in vertices],
                   [sign*(q-s) for q,s in vertices]):
        lo,hi=min(values),max(values)
        assert all(not (10*lo<j*den<10*hi) for j in range(31))


def independent_interpolation_check(roots):
    """Recover every Bernstein numerator from exact point evaluations.

    The evaluations by themselves are not a certificate. The fixed invertible
    polynomial interpolation matrix converts them into all degree-7 homogeneous
    coefficients; their nonnegativity is the full-triangle certificate.
    This independently checks the earlier symbolic expansion.
    """
    exps=[(i,j,DEGREE-i-j) for i in range(DEGREE+1)
          for j in range(DEGREE-i+1)]
    mat=[[i**a*j**b*k**c for a,b,c in exps] for i,j,k in exps]
    inv=invert_rational(mat)
    scale=lcm(*(v.denominator for row in inv for v in row))
    intinv=[[int(v*scale) for v in row] for row in inv]
    for vertices,den,poly,depth in roots:
        check_partition(vertices,den)
        values=[]
        for i,j,k in exps:
            q=i*vertices[0][0]+j*vertices[1][0]+k*vertices[2][0]
            s=i*vertices[0][1]+j*vertices[1][1]+k*vertices[2][1]
            values.append(direct_value(q,s,DEGREE*den))
        recovered=[sum(a*b for a,b in zip(row,values)) for row in intinv]
        assert min(recovered)>=0
        primary=bernstein_numerators(poly,vertices,den)
        assert all(v==scale*primary.get(e,0) for v,e in zip(recovered,exps))
    print('Independent interpolation certificate: all 1200 triangles passed.')
    print('Spline partition and agreement of both exact methods verified.')


if __name__=='__main__':main()
