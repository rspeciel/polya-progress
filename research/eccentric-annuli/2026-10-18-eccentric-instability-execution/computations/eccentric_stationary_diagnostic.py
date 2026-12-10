"""Floating diagnostic for a stationary eccentric-annulus eigenvalue.

Requires NumPy and SciPy. Run with:
    python3 eccentric_stationary_diagnostic.py

This is not an interval certificate. It computes three conforming Galerkin
approximations with floating quadrature, matrix derivatives and finite
second differences. The separate eccentric_concentric_certificate.py
contains the exact-rational, standard-library-only certificate.
"""
import numpy as np
from scipy.linalg import eigh
from scipy.special import roots_legendre, eval_jacobi
from scipy.optimize import root

class AnnulusGalerkin:
    def __init__(self, nr=10, m=10, nq=None, nt=None, radial_basis='jacobi'):
        nq = nq or 2*nr+16
        nt = nt or 4*m+32
        s, ws = roots_legendre(nq)
        s, ws = (s+1)/2, ws/2
        theta = 2*np.pi*np.arange(nt)/nt
        self.s = np.repeat(s,nt)
        self.c = np.tile(np.cos(theta),nq)
        self.t = np.tile(np.sin(theta),nq)
        self.weights = np.repeat(ws,nt)*2*np.pi/nt
        n = np.arange(1,nr+1)
        if radial_basis == 'sine':
            radial = np.sin(np.pi*s[:,None]*n)
            dradial = np.cos(np.pi*s[:,None]*n)*(np.pi*n)
        else:
            jacobi = np.column_stack([eval_jacobi(j-1,1,1,2*s-1) for j in n])
            djacobi = np.column_stack([np.zeros_like(s) if j==1 else (j+2)*eval_jacobi(j-2,2,2,2*s-1) for j in n])
            radial = s[:,None]*(1-s[:,None])*jacobi
            dradial = (1-2*s[:,None])*jacobi+s[:,None]*(1-s[:,None])*djacobi
        self.basis = {}
        for parity in ('even','odd'):
            angular_m = np.arange(0 if parity=='even' else 1,m+1)
            if parity == 'even':
                angular = np.cos(theta[:,None]*angular_m)
                dangular = -np.sin(theta[:,None]*angular_m)*angular_m
            else:
                angular = np.sin(theta[:,None]*angular_m)
                dangular = np.cos(theta[:,None]*angular_m)*angular_m
            def product(a,b):
                return (a[:,None,:,None]*b[None,:,None,:]).reshape(nq*nt,-1)
            self.basis[parity] = tuple(product(a,b) for a,b in ((radial,angular),(dradial,angular),(radial,dangular)))

    def matrices(self,r,d,parity):
        s,c,t,w = self.s,self.c,self.t,self.weights
        radical = np.sqrt(1-d*d*t*t)
        outer = -d*c+radical
        outer_theta = d*t-d*d*t*c/radical
        width = outer-r
        rho = r+s*width
        aa = (rho/width+s*s*outer_theta*outer_theta/(rho*width))*w
        bb = width/rho*w
        cc = -s*outer_theta/rho*w
        mass = rho*width*w
        phi,ps,pt = self.basis[parity]
        mixed = ps.T@(cc[:,None]*pt)
        energy = ps.T@(aa[:,None]*ps)+pt.T@(bb[:,None]*pt)+mixed+mixed.T
        b = phi.T@(mass[:,None]*phi)
        return energy,b

    def spectrum(self,r,d,parity,count=30,derivatives=False):
        a,b = self.matrices(r,d,parity)
        ev,v = eigh(a,b,subset_by_index=(0,min(count,a.shape[0])-1),check_finite=False)
        q = 1-r*r
        if not derivatives:
            return q*ev
        gradients=[]
        for axis in (0,1):
            rr,dd = complex(r),complex(d)
            if axis == 0: rr += 1e-25j
            else: dd += 1e-25j
            ac,bc = self.matrices(rr,dd,parity)
            da,db = ac.imag/1e-25,bc.imag/1e-25
            dl = np.sum(v*(da@v),axis=0)-ev*np.sum(v*(db@v),axis=0)
            gradients.append(q*dl+(-2*r*ev if axis==0 else 0))
        return q*ev,np.array(gradients).T


def main():
    import json
    rt = np.array([0.16803, 0.68796])
    for nr, m in ((10, 16), (14, 20), (18, 24)):
        g = AnnulusGalerkin(nr=nr, m=m, nq=2*nr+20, nt=4*m+32)
        def gradient(rt):
            r, t = rt
            if not (0 < r < 1 and 0 < t < 1):
                raise ValueError("Iteration left the admissible parameter region")
            zeta, grad = g.spectrum(r, (1-r)*t, 'even', count=8, derivatives=True)
            gr = grad[-1]
            return np.array([gr[0]-t*gr[1], (1-r)*gr[1]])/zeta[-1]
        sol = root(gradient, rt, tol=2e-9)
        rt = sol.x
        residual = float(np.linalg.norm(gradient(rt)))
        if residual > 1e-7:
            raise RuntimeError("Stationary solver residual is too large")
        r, t = rt
        d = (1-r)*t
        even = g.spectrum(r, d, 'even', count=12)
        odd = g.spectrum(r, d, 'odd', count=12)
        zeta = even[7]
        h = 2e-5
        hess_rt = np.column_stack([
            (gradient(rt+h*np.eye(2)[a])-gradient(rt-h*np.eye(2)[a]))/(2*h)
            for a in (0, 1)
        ])*zeta
        jacobian = np.array([[1., 0.], [-t, 1-r]])
        inverse = np.linalg.inv(jacobian)
        hess_rd = inverse.T@hess_rt@inverse
        asymmetry = float(np.max(np.abs(hess_rd-hess_rd.T)))
        hess_rd = (hess_rd+hess_rd.T)/2
        result = {
            'radial_modes': nr, 'max_angular_order': m,
            'radial_quadrature': 2*nr+20, 'angular_quadrature': 4*m+32,
            'r': float(r), 'd': float(d), 't': float(t),
            'normalized_eigenvalue': float(zeta),
            'computed_full_rank': 8+int(np.sum(odd<zeta)),
            'normalized_gradient_residual': residual,
            'hessian_in_r_d': hess_rd.tolist(),
            'hessian_eigenvalues': np.linalg.eigvalsh(hess_rd).tolist(),
            'unsymmetrized_hessian_asymmetry': asymmetry,
            'nearby_computed_eigenvalues': sorted(np.concatenate([even, odd]))[11:16]
        }
        print(json.dumps(result, indent=2), flush=True)

if __name__ == '__main__':
    main()
