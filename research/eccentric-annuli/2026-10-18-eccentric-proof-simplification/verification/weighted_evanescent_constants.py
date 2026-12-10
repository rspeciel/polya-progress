"""Exact rational checks for weighted_evanescent_tail_proof.tex."""
from fractions import Fraction as F
from math import factorial


def exp_upper(x,n=16):
    total=sum(x**j/F(factorial(j)) for j in range(n+1))
    first=x**(n+1)/factorial(n+1)
    ratio=x/F(n+2)
    return total+first/(1-ratio)


def cosh_upper(x,n=8):
    total=sum(x**(2*j)/F(factorial(2*j)) for j in range(n+1))
    first=x**(2*n+2)/factorial(2*n+2)
    ratio=x*x/F((2*n+3)*(2*n+4))
    return total+first/(1-ratio)


def sinh_upper(x,n=8):
    total=sum(x**(2*j+1)/F(factorial(2*j+1)) for j in range(n+1))
    first=x**(2*n+3)/factorial(2*n+3)
    ratio=x*x/F((2*n+4)*(2*n+5))
    return total+first/(1-ratio)


assert cosh_upper(F(887,2000)) < F(11,10)
assert cosh_upper(F(27,100)) < F(1037,1000)
assert sinh_upper(F(27,100)) < F(137,500)
assert exp_upper(F(17,10)) < F(11,2)
assert sum(F(22,25)**j/factorial(j) for j in range(5)) > F(50,21)
assert F(229,50)**2 < 21 < F(4583,1000)**2
assert F(50,687) < F(27,100)**2
assert F(121,21) < F(241,100)**2
assert F(1037,1000)+F(241,100)*F(137,500) < F(17,10)
assert F(34,5)+F(1,24) < F(441,64)
assert F(22,7) < F(89,50)**2
assert F(22,7)**2*F(89,50) < F(88,5)
assert 21*F(88,5)*F(11,2) < 2048
assert F(11,10)*F(887,2000)-F(4583,10000) > F(59,2000)
assert F(200,29) < 7
print('PASS: all evanescent-tail constants verified by exact rational arithmetic.')
