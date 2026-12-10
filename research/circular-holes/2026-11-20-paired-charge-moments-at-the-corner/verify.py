"""Rational lower areas for a signed loss at the corner energy."""

from fractions import Fraction as F


N = 640
EUNIT = 2*N*N
UNIT = 10**6
TAIL = 9*UNIT//4
PILO, PIHI = F(314159, 100000), F(355, 113)
PAIRS = ((1, 0), (0, 1), (1, 1), (1, -1))


def ceil(a, b):
    return -((-a)//b)


def tau_bound(a):
    """Two polynomial coefficients in the layer-area dual inequality."""
    def m(i, j):
        r = i+j
        integ = (a**(r+1) + PILO**(-r-1)/r)/(4*(r+1))
        return i*j*a**(r-1)/(r-1) + 2*PIHI**2*integ

    a11, a12, a22 = m(1, 1), m(1, 2), m(2, 2)
    det = a11*a22-a12*a12
    c = (a22*a-a12*a*a)/det
    d = (a11*a*a-a12*a)/det
    assert det > 0 and c >= 0 and d >= 0
    return a-c*a-d*a*a


def caps(w):
    """Ceiling, in UNITs, of each allowed pair weight."""
    W = F(w, UNIT)
    result = []
    for q in (2, 4):
        lo, hi = 0, min(w, ceil(2*UNIT, 1+q))
        minimum = lambda u: u + 2*(1+4*q)*W*W*max(0, u/((1+q)*W*W)-1)**2
        while hi-lo > 1:
            md = (lo+hi)//2
            if minimum(F(md, UNIT)) > W:
                hi = md
            else:
                lo = md
        result.append(hi)
    return result


def energies(x, y, i, j):
    left, bottom = x+2*N*i, y+2*N*j
    # The bounds are integers in units of 1/(2N^2).
    xmin = min(left**2, (left+1)**2)
    ymin = min(bottom**2, (bottom+1)**2)
    return (xmin+ymin, max(left**2, (left+1)**2)+max(bottom**2, (bottom+1)**2))


def scores(x, y, i):
    low, high = energies(x, y, i, 0)
    if high >= EUNIT:
        return None
    excess = []
    for dx, dy in PAIRS:
        q = 2*(dx*dx+dy*dy)
        lows = []
        for sign in (-1, 1):
            ll, hh = energies(x, y, i+sign*dx, sign*dy)
            if ll <= EUNIT < hh or ll == EUNIT:
                return None
            lows.append(ll-EUNIT)
        l1,l2 = lows
        score = ceil((1+q)*EUNIT*UNIT*(l1+l2), 2*l1*l2)
        if score > TAIL:
            excess.append((score-TAIL, int(q==4)))
    return EUNIT-low, sorted(excess, reverse=True)


def marked(row, w, c):
    if row is None:
        return False
    d, excess = row
    bound = TAIL*w
    rem = w
    for gain, index in excess:
        mass = min(rem, c[index])
        bound += gain*mass
        rem -= mass
    return d*bound < EUNIT*UNIT**2


def main():
    start, stop = 455, 680
    # The old near-solid checker at tau=1209/10000 covers the join.
    assert tau_bound(F(start,1000)) < F(1209,10000)
    params = []
    for z in range(start+1, stop+1):
        tau = tau_bound(F(z,1000))
        w = UNIT*tau/(1-tau)
        w = ceil(w.numerator, w.denominator)
        c = caps(w)
        if params:
            assert params[-1][0] <= w and all(a<=b for a,b in zip(params[-1][1],c))
        params.append((w,c))
    last_good = [0]*len(params)
    for x in range(N):
        for y in range(x+1):
            rows = scores(x,y,0), scores(x,y,-1)
            lo, hi = -1,len(params)
            while hi-lo>1:
                md = (lo+hi)//2
                w,c = params[md]
                if marked(rows[0],w,c) or marked(rows[1],w,c):
                    lo = md
                else:
                    hi = md
            if lo>=0:
                last_good[lo] += 1 if x==y else 2
    count = 0
    worst = None
    for j in range(len(params)-1,-1,-1):
        count += last_good[j]
        area_left = F(start+j,1000)
        # The free mean is pi/2; every marked cell loses at least one.
        margin = 2*F(count,N*N)/PIHI-(1-area_left)
        worst = min(worst, (margin,area_left,count)) if worst else (margin,area_left,count)
        assert margin>0, (area_left,margin,count)
    print("grid =",N,"bins =",len(params),"worst =",worst)


if __name__ == "__main__":
    main()
