from mpmath import iv
iv.dps = 40
I = iv.mpf
v = I(9)/799
g = I(7200)/718301
gs = (g+v)/(1-g/6)-v
nu = v/gs
k2 = 1+nu
err = I(['-1e-11','1e-11'])
derr = I(['-1e-9','1e-9'])

def b(a):
    z = a*a/4
    def j(n):
        s, term = I(0), (a/2)**n
        for i in range(25):
            s += term
            term *= -z/((i+1)*(i+n+1))
        return s+I(['-1e-55','1e-55'])
    return j(1)/j(0)

def step(x,u,d,h):
    assert abs(u) < 3 and abs(d) < 3
    assert abs(h) <= I('0.5')
    c = [u,d]
    for n in range(54):
        prev = c[n-1] if n else 0
        source = x if n == 0 else 1 if n == 1 else 0
        c.append((-(n+1)**2*c[n+1]-k2*(x*c[n]+prev)
                  +nu*source)/(x*(n+1)*(n+2)))
    p, q = c[-1], 55*c[-1]
    for n in range(54,-1,-1):
        p = p*h+c[n]
        if n:
            q = q*h+n*c[n]
    return p+err, q+derr

def evaluate(a,R):
    x,u,d = a,I(1),-b(a)
    for i in range(2):
        u,d = step(x,u,d,I('0.5'))
        x += I('0.5')
    return step(x,u,d,R-x)

def enclosed(x,lo,hi):
    assert x > I(lo) and x < I(hi)

a0,a1 = I('1.44848'),I('1.44849')
a = I(['1.44848','1.44849'])
r0,r1,rc = I('2.899'),I('2.901'),I('2.900')
r = I(['2.899','2.901'])
enclosed(evaluate(a,r0)[1],'-0.001437','-0.000867')
enclosed(evaluate(a,r1)[1],'0.000801','0.001374')
enclosed(evaluate(a0,rc)[0],'3.481e-6','3.487e-6')
assert abs(evaluate(a0,r)[1]) < I('0.001295')
enclosed(evaluate(a1,rc)[0],'-3.239e-6','-3.234e-6')
M = iv.pi*(a*a+(nu*(r*r-a*a)-2*a*b(a))/k2)
enclosed(M,'12.68502','12.70461')
assert I('12.685')/gs > I('1261.025')
print(M)
