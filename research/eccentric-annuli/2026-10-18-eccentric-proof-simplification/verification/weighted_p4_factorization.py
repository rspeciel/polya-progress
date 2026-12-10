"""Exact verification of the P4 minorant identity over Q(sqrt(5))."""
from fractions import Fraction as F


def K(a=0,b=0):
    return F(a),F(b)


def add(x,y):
    return x[0]+y[0],x[1]+y[1]


def neg(x):
    return -x[0],-x[1]


def mul(x,y):
    return x[0]*y[0]+5*x[1]*y[1],x[0]*y[1]+x[1]*y[0]


def pa(x,y):
    return [add(x[i] if i<len(x) else K(),y[i] if i<len(y) else K())
            for i in range(max(len(x),len(y)))]


def pm(x,y):
    out=[K() for _ in range(len(x)+len(y)-1)]
    for i,u in enumerate(x):
        for j,v in enumerate(y):
            out[i+j]=add(out[i+j],mul(u,v))
    return out


def verify():
    T=[[K(1)],[K(),K(1)]]
    for n in range(2,9):
        T.append(pa([K()]+[mul(K(2),c) for c in T[-1]],
                    [neg(c) for c in T[-2]]))
    alpha=K(F(8,5),F(-2,5))
    beta=[K(F(-16,25),F(-2,25)),K(F(-12,25),F(7,25)),
          K(F(-8,25),F(3,25)),K(F(-4,25),F(2,25))]
    difference=pa([K(2),K(-2)],[neg(alpha)])
    for h,b in enumerate(beta,1):
        difference=pa(difference,[neg(mul(b,c)) for c in T[2*h]])
    quadratic=[K(F(1,4)),K(0,F(-1,2)),K(1)]
    cubic=[K(1,1),K(-4,5),K(24,-8),K(-16,8)]
    factored=pm(pm([K(1),K(-1)],pm(quadratic,quadratic)),cubic)
    factored=[mul(K(F(32,25)),c) for c in factored]
    assert difference==factored
    # Coefficients of the cubic are positive when 2<sqrt(5)<3.
    assert 2*2<5<3*3
    assert add(alpha,sum_pairs(beta))==K()
    print('PASS: P4 factorization verified coefficient by coefficient in Q(sqrt(5)).')


def sum_pairs(xs):
    out=K()
    for x in xs:
        out=add(out,x)
    return out


if __name__=='__main__':
    verify()
