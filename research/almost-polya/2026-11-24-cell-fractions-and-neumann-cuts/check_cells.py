"""Exact costs, corner obstruction, full-square counts and coarse parent tests."""
from fractions import Fraction as F
from math import isqrt


def pi_bounds():
    def atan(z):
        base = sum((-1)**j * z**(2*j+1)/(2*j+1) for j in range(11))
        return base-z**23/23, base
    a,b = atan(F(1,5)); c,d = atan(F(1,239))
    return 16*a-4*d,16*b-4*c


def square_modes(m, t, lo, hi):
    # Nonnegative frequencies on the Neumann square. Isolate the thin shell.
    inner = m*m*t/hi**2
    outer = m*m*t/(lo**2*(1-t/4))
    count = 0
    for i in range(isqrt(int(outer))+1):
        lower = inner-i*i
        first = isqrt(int(lower))+1 if lower >= 0 else 0
        count += first
        for j in range(first,isqrt(int(outer-i*i))+1):
            low = high = 0
            for k in (i,j):
                x,z=lo*k/(2*m),hi*k/(2*m)
                low+=4*(x-z**3/6)**2
                high+=4*(z-z**3/6+z**5/120)**2
            if high<=t:
                count+=1
            elif low<=t:
                raise ArithmeticError("sine enclosure does not isolate a mode")
    return count


def test_case(h, split, quant, alpha, wall, corner, m):
    lo,hi=pi_bounds()
    g=h*h/((1-split)*(1-h*h/9))
    potential=9*split/(1-split)
    k=1+F(637,1000)*h+h*h/12
    rounded=1+k/quant if quant else k
    factor=(g/h**2)*(alpha*rounded+k*(F(4*wall,m)+F(4*corner,m*m)))
    theta=1-g/4
    assert factor<F(100,99) and alpha*theta>1
    # All rectangle modes obey the lower bounds used in the text.
    if quant:
        assert potential>=g and (quant*potential/(potential+g)).denominator!=1
        assert lo**2*theta>4*15**2*g
        assert F(201,10)**2*g*theta>4 and F(24,100)**2>F(239,100)**2*g
        assert F(239,100)>2/theta and hi/g<corner
        assert 1/theta<F(1003,1000)
    count=square_modes(m,g,lo,hi)
    full_cost=alpha*m*m+4*wall*m+4*corner
    slack=full_cost-4*hi*count/g
    assert int(full_cost-4*lo*count/g)==int(slack)
    print(f"side {m}, threshold {g}, potential {potential}, transfer {factor}")
    print(f"  full square: {count} modes, admissible cost loss {int(slack)}")
    if quant:
        print(f"  interior missing sites with arbitrary placements: {int(slack/alpha)}")
        assert int((full_cost-4*lo*count/g)/alpha)==int(slack/alpha)
    return count,slack


def main():
    lo,hi=pi_bounds()
    assert 4/lo<F(1274,1000)
    h=F(1,128);t=h*h/(1-h*h/9)
    assert 8*(hi/(4*288+2))**2<t
    assert t*(F(10003,10000)*288**2+256*288)<4*lo
    print("side-288 corner disproves the original face-only test")
    test_case(h,F(0),0,F(10003,10000),270,210000,230400)
    test_case(F(1,10),F(1,800),4096,F(10027,10000),25,1300,23000)


if __name__=="__main__":
    main()
