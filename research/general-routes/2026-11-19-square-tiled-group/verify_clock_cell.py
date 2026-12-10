"""Verify a clock/shift cell upper bound using integer conforming P1 vectors.

Standard-library replay: python3 verify_clock_cell.py
The certificate encodes a trial vector for each rational twist rectangle.
"""
from fractions import Fraction as F
from pathlib import Path
import gzip
import struct
from collections import defaultdict

CERTIFICATE = Path(__file__).with_name('clock_cell_vectors.gz')
THRESHOLD = F(83, 20)
RADIUS = F(21, 20)
ROOT_LO = F(1732050, 10**6)
ROOT_HI = F(1732051, 10**6)
assert ROOT_LO**2 < 3 < ROOT_HI**2


def vertex(i, j, n):
    # Cubic grading toward each corner. Common denominator n**3.
    cx, cy = (n if 2*i > n else 0), (n if 2*j > n else 0)
    dx, dy = i-cx, j-cy
    scale = 4*max(abs(dx), abs(dy))**2
    return cx*n*n+dx*scale, cy*n*n+dy*scale


def triangles(n):
    result = []
    for i in range(n):
        for j in range(n):
            bl, br, tr, tl = (i,j), (i+1,j), (i+1,j+1), (i,j+1)
            for nodes in [(bl, br, tr), (tr, tl, bl)]:
                (x0,y0),(x1,y1),(x2,y2) = (vertex(*node,n) for node in nodes)
                d = (x1-x0)*(y2-y0)-(x2-x0)*(y1-y0)
                assert d > 0
                gx = (y1-y2, y2-y0, y0-y1)
                gy = (x2-x1, x0-x2, x1-x0)
                result.append(([i*(n+1)+j for i,j in nodes], d, gx, gy))
    assert sum(t[1] for t in result) == 2*n**6
    return result


def traces(n, data):
    # The common nodal scalar is immaterial. Work in a+i*sqrt(3)*b.
    out = []
    for i in range(n+1):
        for j in range(n+1):
            row = []
            for s in range(3):
                base = (i%n)*n+j%n
                shift = (s-1)%3 if j==n else s
                if not base:
                    a = b = 0
                else:
                    off = 6*(base-1)+2*shift
                    a, b = data[off], data[off+1]
                if i!=n or s==0:
                    row.append((2*a,2*b))
                elif s==1:  # (2a+2i sqrt(3)b) times omega
                    row.append((-a-3*b,a-b))
                else:       # times omega squared
                    row.append((-a+3*b,-a-b))
            out.append(row)
    return out


def moments(n, mesh, data):
    values = traces(n, data)
    energies = defaultdict(int)
    mass = jx = jy = 0
    for (i,j,k), det, (sx,tx,ux), (sy,ty,uy) in mesh:
        for (a,b),(c,d),(e,f) in zip(values[i],values[j],values[k]):
            ax,bx = sx*a+tx*c+ux*e,sx*b+tx*d+ux*f
            ay,by = sy*a+ty*c+uy*e,sy*b+ty*d+uy*f
            sa,sb = a+c+e,b+d+f
            energies[det] += ax*ax+ay*ay+3*(bx*bx+by*by)
            mass += det*(a*a+c*c+e*e+sa*sa+3*(b*b+d*d+f*f+sb*sb))
            jx += sa*bx-sb*ax
            jy += sa*by-sb*ay
    kinetic = sum(F(total,2*d) for d,total in energies.items())
    return kinetic, F(mass,24*n**6), F(jx,6*n**3), F(jy,6*n**3)


def rectangle(q, i, j):
    def coordinate(k): return -RADIUS + 2*RADIUS*k/q
    return [(coordinate(x),coordinate(y)) for x in (i,i+1) for y in (j,j+1)]


def upper(mom, x, y):
    kinetic, mass, jx, jy = mom
    assert mass > 0
    current = 2*(x*jx+y*jy)
    return (kinetic+max(ROOT_LO*current,ROOT_HI*current))/mass+x*x+y*y


def main():
    with gzip.open(CERTIFICATE,'rb') as stream:
        assert stream.read(8) == b'ABP1v001'
        n,q = struct.unpack('<2H',stream.read(4))
        mesh = triangles(n)
        decoder = struct.Struct('<'+'i'*(6*(n*n-1)))
        worst = F(0)
        for i in range(q):
            for j in range(q):
                vector = decoder.unpack(stream.read(decoder.size))
                mom = moments(n,mesh,vector)
                bound = max(upper(mom,x,y) for x,y in rectangle(q,i,j))
                assert bound < THRESHOLD, (i,j,float(bound))
                worst = max(worst,bound)
        assert stream.read(1) == b''
    print(f'{q*q} rectangles, {n} subdivisions per side, largest upper bound {float(worst):.10f}')
    print('Every rectangle passed the exact rational comparison with 83/20.')

if __name__ == '__main__':
    main()
