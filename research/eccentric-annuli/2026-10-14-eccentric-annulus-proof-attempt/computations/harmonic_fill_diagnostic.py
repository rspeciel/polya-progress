"""Unvalidated conforming disk-basis diagnostic for a stronger target.

This computes floating-point approximations to conforming Ritz values for
weighted eigenvalues with mass in the eccentric annulus. The exact-integral
Ritz values would be upper bounds; these unvalidated numerical approximations
are not certified bounds. Values above the Pólya line establish no lower bound.
Quadrature, Bessel roots, and matrix eigensolutions use ordinary floating point;
quadrature-induced mass-matrix definiteness is not separately verified.
Run with numpy/scipy installed; results are written beside this script.
"""
import json
from pathlib import Path
import numpy as np
import scipy
from scipy.special import jn_zeros, jv
from scipy.linalg import eigh
from numpy.polynomial.legendre import leggauss

CUT = 1600.0
RADIAL_QUADRATURE = 36
ANGULAR_QUADRATURE = 128
MAX_RANK = 60
modes = []
for m in range(41):
    for z in jn_zeros(m, 18):
        if z*z < CUT:
            modes.append((m, float(z), False))
            if m:
                modes.append((m, float(z), True))
modes.sort(key=lambda item: item[1])
lam = np.array([z*z for m, z, sine in modes])
n = len(lam)
xg, wg = leggauss(RADIAL_QUADRATURE)
rr = np.sqrt((xg + 1)/2)
wr = wg/4
th = np.arange(ANGULAR_QUADRATURE)*2*np.pi/ANGULAR_QUADRATURE
results = []
for radius in [.2, .5, .75, .9]:
    for eta in [.5, .95]:
        d = eta*(1-radius)
        xx = d + radius*rr[:, None]*np.cos(th)
        yy = radius*rr[:, None]*np.sin(th)
        rho = np.hypot(xx, yy).ravel()
        theta = np.arctan2(yy, xx).ravel()
        weights = np.repeat(wr, ANGULAR_QUADRATURE)*radius**2*2*np.pi/ANGULAR_QUADRATURE
        basis = []
        for m, z, sine in modes:
            phi = jv(m, z*rho)/(np.sqrt(np.pi)*abs(jv(m+1, z)))
            if m:
                phi *= np.sqrt(2)*(np.sin(m*theta) if sine else np.cos(m*theta))
            basis.append(phi*np.sqrt(weights))
        basis = np.array(basis)
        mass = np.eye(n)-basis@basis.T
        compact = mass/np.sqrt(lam[:, None]*lam[None, :])
        ev = eigh(compact, subset_by_index=[n-MAX_RANK, n-1], eigvals_only=True)[::-1]
        mu = 1/ev
        ratios = (1-radius**2)*mu/(4*np.arange(1, MAX_RANK+1))
        idx = int(np.argmin(ratios))
        row = dict(radius=radius, eccentricity=d, minimum_ratio=float(ratios[idx]),
                   minimizing_rank=idx+1, first_rank_ratio=float(ratios[0]),
                   weighted_ritz_eigenvalues=mu.tolist(), ratios=ratios.tolist())
        results.append(row)
        print({k: v for k, v in row.items() if isinstance(v, (int, float))}, flush=True)
output = dict(status='floating-point approximations to conforming Ritz values (upper bounds with exact integrals); no certified bound',
              mass_matrix_definiteness='not separately verified after quadrature',
              numpy=np.__version__, scipy=scipy.__version__, basis_size=n,
              disk_spectral_cut=CUT, radial_quadrature=RADIAL_QUADRATURE,
              angular_quadrature=ANGULAR_QUADRATURE, modes=modes, cases=results)
Path(__file__).with_suffix('.json').write_text(json.dumps(output, indent=2)+'\n')
