"""Bounded signed degree-three minimax diagnostic; no spectral scan.

Run with numpy/scipy installed. The optimizer is not a certificate.
The rounded positive weight has a separate Arb interval check below.
"""
import json
from pathlib import Path

import numpy as np
from scipy.linalg import toeplitz
from scipy.optimize import brentq, minimize
from flint import arb, ctx

B2 = np.sqrt(np.pi / 2)
B3 = np.sqrt(2 * np.pi / np.sqrt(3))
R2, R3 = B2 / (2 * np.pi), B3 / (3 * np.pi)


def solve(rho):
    def matrix(x):
        return toeplitz([
            rho / 2, 1j * rho / np.pi,
            1j * rho / (2 * np.pi) + R2 * (x[0] + 1j * x[1]),
            1j * rho / (3 * np.pi) + R3 * (x[2] + 1j * x[3]),
        ])

    constraints = [
        {"type": "ineq", "fun": lambda x: 1 - x[0] ** 2 - x[1] ** 2},
        {"type": "ineq", "fun": lambda x: 1 - x[2] ** 2 - x[3] ** 2},
        {"type": "ineq", "fun": lambda x: np.linalg.eigvalsh(matrix(x)) - x[4]},
    ]
    solution = minimize(
        lambda x: -x[4], [-.55, -.83, -.997, .08, 0.], method="SLSQP",
        constraints=constraints, options={"ftol": 1e-12, "maxiter": 600},
    )
    vals, vecs = np.linalg.eigh(matrix(solution.x))
    return solution, vals, vecs


root = brentq(lambda rho: solve(rho)[0].x[4], 3.0, 3.5, xtol=1e-10)
solution, vals, vecs = solve(root)
p = vecs[:, 0]
p *= np.exp(-1j * np.angle(p[0]))
rounded = [[int(round(1000 * z.real)), int(round(1000 * z.imag))] for z in p]

# Exact integer autocorrelations for |sum (a_j+i b_j) z^j|^2 / norm.
norm = sum(a*a+b*b for a, b in rounded)
correlations = []
for n in range(1, 4):
    re = sum(rounded[j+n][0]*rounded[j][0] + rounded[j+n][1]*rounded[j][1]
             for j in range(4-n))
    im = sum(rounded[j+n][1]*rounded[j][0] - rounded[j+n][0]*rounded[j][1]
             for j in range(4-n))
    correlations.append([re, im])

ctx.prec = 192
pi = arb.pi()
c = -arb(1)/2 - 2*sum(arb(im)/(norm*n*pi)
                        for n, (re, im) in enumerate(correlations, 1))
P = (pi/2).sqrt()/(2*pi) * arb(sum(x*x for x in correlations[1])).sqrt()/norm
P += (2*pi/arb(3).sqrt()).sqrt()/(3*pi) * arb(sum(x*x for x in correlations[2])).sqrt()/norm
margin = arb(17)/5*c-2*P
assert c > 0 and margin > 0

rho = arb(3)/4
poisson_u2 = rho * (4/pi**4 + 1/(4*pi**2)).sqrt()
poisson_u3 = rho * (4/pi**3 + 1/(3*pi))
rad2 = (pi/2).sqrt()/(2*pi)
rad3 = (2*pi/arb(3).sqrt()).sqrt()/(3*pi)
assert poisson_u2 < rad2 and poisson_u3 < rad3
receipt = {
    "status": "bounded optimizer diagnostic plus separate Arb inequality certificate",
    "critical_rho_diagnostic": root,
    "optimizer_success": bool(solution.success),
    "optimizer_message": solution.message,
    "optimizer_disk_coordinates": solution.x.tolist(),
    "optimizer_eigenvalues": vals.tolist(),
    "unrounded_weight_coefficients": [[float(z.real), float(z.imag)] for z in p],
    "rounded_weight_integer_coefficients": rounded,
    "rounded_weight_squared_norm": norm,
    "rounded_weight_autocorrelation_numerators": correlations,
    "arb_precision_bits": 192,
    "rounded_weight_c": str(c),
    "rounded_weight_P": str(P),
    "rounded_weight_threshold_2P_over_c": str(2*P/c),
    "certified_margin_17c_over_5_minus_2P": str(margin),
    "poisson_rho": "3/4",
    "poisson_second_disk_slack": str(rad2-poisson_u2),
    "poisson_third_disk_slack": str(rad3-poisson_u3),
    "poisson_uniform_positive_margin": str(rho*(pi-2)/(2*(pi+2))),
}
destination = Path(__file__).with_name("optimization_receipt.json")
destination.write_text(json.dumps(receipt, indent=2) + "\n")
print(json.dumps(receipt, indent=2))
