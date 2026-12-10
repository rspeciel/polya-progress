"""All-rank and all-time scalar certificate; only the Python standard library."""

from fractions import Fraction as F
from math import factorial, isqrt


ROOTS = [(0, '2.40482'), (1, '3.83170'), (2, '5.13562'), (0, '5.52007'),
         (3, '6.38015'), (1, '7.01558'), (4, '7.58834'), (2, '8.41724'),
         (0, '8.65372'), (5, '8.77148')]
ONE = 2**80


def check(ok, message):
    if not ok:
        raise ArithmeticError(message)


def ceil_frac(x):
    return -((-x.numerator)//x.denominator)


def exp_bounds(x, n=100):
    """Taylor degrees n+1,n for exp(-x), where n is even."""
    term = total = F(1)
    for j in range(1, n+2):
        previous = total
        term *= -x/j
        total += term
    return total, previous


def bessel_sign(m, x):
    term = total = F(1, factorial(m))
    for j in range(1, 42):
        previous = total
        term *= -x*x/(4*j*(m+j))
        total += term
    check(total*previous > 0, 'Bessel sign isolation')
    return 1 if total > 0 else -1


def disk_data():
    pi_lo, pi_hi = F('3.14159'), F('3.14160')
    atan_lo = sum(F((-1)**j, (2*j+1)*5**(2*j+1)) for j in range(6))
    atan_hi = atan_lo + F(1,13*5**13)
    check(16*atan_lo-4*F(1,239) > pi_lo and
          16*atan_hi-4*(F(1,239)-F(1,3*239**3)) < pi_hi, 'Machin bounds')
    roots = [(m,F(x)) for m,x in ROOTS]
    def width(r):
        return F(1,100000) if r == roots[0][1] else F(2,100000)
    for m in range(7):
        intervals = [(r,r+width(r)) for order,r in roots if order == m]
        grid = sorted(set(map(F,range(1,10))) | {F('9.7')} | {x for pair in intervals for x in pair})
        signs = [bessel_sign(m,x) for x in grid]
        changes = [(l,r) for l,r,a,b in zip(grid,grid[1:],signs,signs[1:]) if a != b]
        check(changes == intervals and signs[0] == 1, 'disk roots at order '+str(m))
    check(pi_lo*F('9.7')**2 > 295, 'omitted disk levels')
    levels = [(pi_lo*r*r,pi_hi*(r+width(r))**2) for m,r in roots for _ in range(1 if m==0 else 2)]
    check(all(x == y or x[1]<y[0] for x,y in zip(levels, levels[1:])), 'disk ordering')
    upper_heat = sum(exp_bounds(l/20)[1] for l,_ in levels)
    upper_heat += 295/(4*pi_lo)*exp_bounds(F(295,20)-1)[1]
    check(upper_heat < F('0.647061'), 'disk heat at 1/20')
    return levels


def lower_bound(ref):
    # All energy coordinates here are integers in units of 1/1000.
    B, H = 37268, 22775
    check((25*F(B,1000)-40*ref[0][0])/9 < F(H,1000), 'pentagonal cap')
    S = H+2*B
    T = H*H+2*B*B
    step = int(ONE*exp_bounds(F(1,20000), 6)[0])
    lut = [ONE]

    def heat(x):
        while len(lut) <= x:
            lut.append(lut[-1]*step//ONE)
        return lut[x]

    target = ceil_frac(F('0.647061')*ONE)
    head = heat(H)+2*heat(B)
    check(head+heat(56000)>target, 'low fourth level')
    # Upper Yang caps at ranks 4 and 5, ignoring the unknown fourth summand at rank 5.
    for z,r in [(100000,0),(120000,1)]:
        coef = 9-r
        check(coef*z*z-12*S*z+9*T>0 and 2*coef*z>12*S, 'coarse Yang box')
    pending = [(56000,100000,56000,120000)]
    counts = [0,0,0]
    while pending:
        a,b,d,e = pending.pop()
        if a>e:
            counts[0] += 1
            continue
        # At z=x5, minimize the quadratic lower bound over z in [d,e].
        # The distance of 3*x4 from 2*x5 makes the fourth summand >= dist^2/3-z^2/3.
        dist = max(0,3*a-2*e,2*d-3*b)
        zz = min(4*e,max(4*d,3*S))  # four times the minimizer of 8z²-12Sz
        if 8*zz*zz-48*S*zz+16*(9*T+dist*dist)>0:
            counts[0] += 1
            continue
        smax, tmin = S+b+e, T+a*a+d*d
        value = head+heat(b)+heat(e)
        for r in range(5):  # ranks 6 through 10
            coef = 15-r
            disc = 4*smax*smax-coef*tmin
            check(disc >= 0, 'real upper Yang root')
            rounded = (6*smax+3*(isqrt(disc)+1)+coef-1)//coef
            value += heat(rounded)
        if value>target:
            counts[1] += 1
            continue
        check(max(b-a,e-d)>1, 'unresolved box '+str((a,b,d,e)))
        counts[2] += 1
        if b-a >= e-d:
            m=(a+b)//2
            pending.extend([(a,m,d,e),(m,b,d,e)])
        else:
            m=(d+e)//2
            pending.extend([(a,b,d,m),(a,b,m,e)])
    print('Yang box certificate: %d impossible, %d heat exclusions, %d bisections.' % tuple(counts))


def upper_obstruction(ref):
    x=list(map(F,('22.801','37.278','37.278','93.3','104.5','131.6','152.9','178.3',
                  '200.7','222.4','222.4','222.4')))
    check(25*x[2]-9*x[0]>40*ref[0][1] and 9*x[2]-5*x[0]>12*ref[0][1], 'fan bounds')
    check(x[0]>ref[0][1] and x[1]>2*ref[0][1] and x[-1]<ref[12][0], 'head and tail ordering')
    S=sum(x)-sum(v for _,v in ref[:12])
    T=sum(v*v for v in x)-sum(l*l for l,_ in ref[:12])
    check(S>0 and 3*T<4*295*S, 'eventual Yang correction')
    sequence=[(v,v) for v in x]+ref[12:]
    for k in range(1,len(sequence)):
        l,h=sequence[k]
        total=sum(max(p*q for p in (l-b,h-a) for q in (l-3*b,h-3*a)) for a,b in sequence[:k])
        check(total < 0, 'Yang threshold '+str(k+1))

    upper=[u for _,u in ref[:12]]
    pos=[i for i in range(12) if x[i]>upper[i]]
    neg=[i for i in range(12) if x[i]<upper[i]]
    check(neg==[1,2] and len(pos)==10, 'signs of heat edits')
    t0,t1=F('0.005'),F('0.12')
    widths=sum(x[i]-upper[i] for i in pos)
    loss=sum(upper[i]-x[i] for i in neg)
    check(widths*exp_bounds(t0*max(x))[0]>loss, 'small heat times')
    check(t1*(x[0]-upper[0])>2*exp_bounds(t1*(x[1]-x[0]))[1], 'large heat times')
    # Enclose all intermediate times: disk terms at the RIGHT grid endpoint,
    # comparison terms at the LEFT. Directed fixed-point updates need two rates only.
    N=1000000
    down=[int(ONE*exp_bounds(v/N,6)[0]) for v in upper]
    up=[ceil_frac(ONE*exp_bounds(v/N,6)[1]) for v in x]
    left=[ONE]*12
    right=[ONE]*12
    smallest=ONE
    for k in range(int(t1*N)):
        right=[v*r//ONE for v,r in zip(right,down)]
        if k>=int(t0*N):
            smallest=min(smallest,sum(right)-sum(left))
        left=[(v*r+ONE-1)//ONE for v,r in zip(left,up)]
    check(smallest>0,'intermediate heat positivity')
    print('All-time heat difference: intermediate lower enclosure >= %d / 2^80.' % smallest)


def main():
    ref=disk_data()
    lower_bound(ref)
    upper_obstruction(ref)
    print('PASS: actual area times lambda_3 > 37.268; abstract all-time/all-rank obstruction at 37.278.')


if __name__ == '__main__':
    main()
