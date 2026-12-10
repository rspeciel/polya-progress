"""Floating-point finite-difference diagnostic on the rank-five annular cluster."""
import argparse
import math


def radial_grid(q, size, order):
    step = (1 - q) / (size + 1)
    r = [q + (i + 1) * step for i in range(size)]
    off = -1 / step**2
    diag = [-2 * off + (order**2 - 0.25) / x**2 for x in r]
    return r, off, diag


def first_level(off, diag):
    # The count below a regular threshold is the negative LDL pivot count.
    lo, hi = 0., 4 * abs(off) + max(diag)
    for _ in range(55):
        level = (lo + hi) / 2
        pivot = diag[0] - level
        negative = pivot <= 0
        for d in diag[1:]:
            if negative:
                break
            pivot = d - level - off**2 / pivot
            negative = pivot <= 0
        if negative:
            hi = level
        else:
            lo = level
    return (lo + hi) / 2


def product(q, size):
    _, off, diag = radial_grid(q, size, 2)
    return (1 - q*q) * first_level(off, diag)


def local_minimum(a, b, size):
    ratio = (math.sqrt(5) - 1) / 2
    c, d = b - ratio*(b-a), a + ratio*(b-a)
    fc, fd = product(c, size), product(d, size)
    for _ in range(31):
        if fc < fd:
            b, d, fd = d, c, fc
            c = b - ratio*(b-a)
            fc = product(c, size)
        else:
            a, c, fc = c, d, fd
            d = a + ratio*(b-a)
            fd = product(d, size)
    return (a+b)/2


def solve(off, diagonal, rhs):
    d, f = diagonal[:], rhs[:]
    for j in range(1, len(d)):
        fac = off / d[j-1]
        d[j] -= fac * off
        f[j] -= fac * f[j-1]
    f[-1] /= d[-1]
    for j in reversed(range(len(f) - 1)):
        f[j] = (f[j] - off * f[j+1]) / d[j]
    return f


def dot(u, v):
    return sum(x*y for x, y in zip(u, v))


def response(q, size, p):
    r, off, diag = radial_grid(q, size, 2)
    lam = first_level(off, diag)
    # Inverse iteration in the unitarily conjugated mesh norm.
    shifted = [d - lam + 0.0001 for d in diag]
    phi = solve(off, shifted, [1.] * size)
    phi = solve(off, shifted, phi)
    norm = math.sqrt(dot(phi, phi))
    phi = [v/norm for v in phi]
    fields = [[x**p for x in r], [(q/x)**p for x in r]]
    src = [[a*v for a, v in zip(field, phi)] for field in fields]
    mass = [dot(s,s) for s in src]
    inner_mean = (2*q*q*math.log(1/q)/(1-q*q) if p == 1 else
                  (q*q-q**(2*p))/((p-1)*(1-q*q)))
    mean = [(1-q**(2*p+2))/((p+1)*(1-q*q)), inner_mean]
    if p == 4:
        # First-order neutrality fixes the one admissible coefficient ratio.
        ratio = -dot(phi,src[0])/dot(phi,src[1])
        g = [a + ratio*b for a,b in zip(*src)]
        value = mass[0] + ratio**2*mass[1]
        for order in (2,6):
            _, off, diag = radial_grid(q,size,order)
            # Add a small regularization only in the singular angular block.
            eta = 1e-7 if order == 2 else 0.
            w = solve(off,[d-lam+eta for d in diag],g)
            value += lam*dot(g,w)
        return value/(mean[0] + ratio**2*mean[1])-1
    a, b, c = mass[0] - mean[0], 0., mass[1] - mean[1]
    for order in (abs(p-2), p+2):
        _, off, diag = radial_grid(q, size, order)
        shifted = [d-lam for d in diag]
        w, v = (solve(off, shifted, s) for s in src)
        a += lam * dot(w, src[0])
        b += lam * dot(w, src[1])
        c += lam * dot(v, src[1])
    # Use the area mean square of each derivative as reference norm.
    a, b, c = a/mean[0], b/math.sqrt(mean[0]*mean[1]), c/mean[1]
    if p == 1:
        return a  # The other Laurent term has no single-valued primitive.
    return (a+c+math.hypot(a-c,2*b))/2


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--size', type=int, default=400)
    parser.add_argument('--max-mode', type=int, default=12)
    args = parser.parse_args()
    q = local_minimum(.02,.65,args.size)
    print('mesh', args.size, 'local minimizing q', q)
    for p in range(1, args.max_mode + 1):
        print(p, 'top', round(response(q, args.size, p),7))
