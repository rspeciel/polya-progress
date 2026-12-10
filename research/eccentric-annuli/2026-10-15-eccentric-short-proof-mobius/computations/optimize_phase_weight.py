"""Diagnostic convex optimization of the absolute stationary-phase budget.

Run with NumPy, SciPy, CVXPY and CLARABEL installed. This is floating-point
optimization, not a continuum/asymptotic certificate. It writes its receipt
beside this script. The dual grid is only diagnostic until checked between
grid points. All harmonics and normalization conventions are explicit below.
"""

from pathlib import Path
import json
import platform
import numpy as np
import scipy
import cvxpy as cp


def amplitude(n):
    """Coefficient multiplying |w_hat(n)| in the absolute F(x) remainder."""
    interior = sum(np.sqrt(np.sin(np.pi*j/n)) for j in range(1, (n+1)//2))
    endpoint = .5 if n % 2 == 0 else 0.
    return 2 / np.sqrt(np.pi) * (interior + endpoint) / n**1.5


def primal(degree):
    # q(theta)=v(theta)^* X v(theta)>=0, with b(q)=1. Thus objective=C(q)
    # equals C(w)/b(w) for the probability density w=q/tr(X).
    X = cp.Variable((degree+1, degree+1), hermitian=True)
    coeff = [cp.sum(cp.diag(X, k=n)) for n in range(1, degree+1)]
    b = -.5*cp.real(cp.trace(X)) + 2/np.pi*sum(cp.imag(c)/n for n,c in enumerate(coeff,1))
    objective = sum(amplitude(n)*cp.abs(coeff[n-1]) for n in range(2,degree+1))
    problem = cp.Problem(cp.Minimize(objective), [X >> 0, b == 1])
    problem.solve(solver="CLARABEL", tol_gap_abs=1e-8, tol_feas=1e-8, tol_gap_rel=1e-8)
    if X.value is None:
        return {"degree":degree,"status":problem.status}
    value = (X.value + X.value.conj().T)/2
    mass = float(np.trace(value).real)
    cs = [np.trace(value, offset=n)/mass for n in range(1,degree+1)]
    return {"degree":degree,"status":problem.status,"ratio_C_over_b":problem.value,
            "boundary_saving":1/mass,"mass_before_normalization":mass,
            "mean_phase":.75+.5/mass,"gram_min_eigenvalue":float(np.linalg.eigvalsh(value).min()),
            "coefficients":[[float(c.real),float(c.imag)] for c in cs]}


def dual(degree, grid=10001):
    # If f >= kappa*(2alpha-3/2) and Fourier amplitudes obey |f_n|<=a_n,
    # then integral f w <= C(w), proving C(w)>=kappa*b(w).
    # Here f_n means the real sine/cosine pair norm, not complex coefficients.
    alpha = np.linspace(0,1,grid)
    n = np.arange(2,degree+1)
    cosine = np.cos(2*np.pi*np.outer(alpha,n))
    sine = np.sin(2*np.pi*np.outer(alpha,n))
    c = cp.Variable(len(n)); s = cp.Variable(len(n)); kappa=cp.Variable()
    constraints=[kappa>=0,cosine@c+sine@s >= kappa*(2*alpha-1.5)]
    constraints += [cp.norm(cp.hstack([c[j],s[j]]),2)<=amplitude(int(nn)) for j,nn in enumerate(n)]
    problem=cp.Problem(cp.Maximize(kappa),constraints)
    problem.solve(solver="CLARABEL",tol_gap_abs=1e-9,tol_feas=1e-9,tol_gap_rel=1e-9)
    dense=np.linspace(0,1,10*grid-9)
    remainder=(np.cos(2*np.pi*np.outer(dense,n))@c.value+
               np.sin(2*np.pi*np.outer(dense,n))@s.value-kappa.value*(2*dense-1.5))
    return {"degree":degree,"grid":grid,"status":problem.status,
            "kappa":float(kappa.value),"dense_check_minimum":float(remainder.min()),
            "cosine":c.value.tolist(),"sine":s.value.tolist()}


def dual_certificate_candidate(degree=10, grid=10001):
    alpha=np.linspace(0,1,grid); n=np.arange(2,degree+1)
    c=cp.Variable(len(n));s=cp.Variable(len(n));margin=cp.Variable()
    constraints=[np.cos(2*np.pi*np.outer(alpha,n))@c+
                 np.sin(2*np.pi*np.outer(alpha,n))@s >= .5*(2*alpha-1.5)+margin]
    # Leave room to round coefficients to exact millionths.
    constraints += [cp.norm(cp.hstack([c[j],s[j]]),2)<=amplitude(int(nn))-1e-4
                    for j,nn in enumerate(n)]
    problem=cp.Problem(cp.Maximize(margin),constraints)
    problem.solve(solver="CLARABEL",tol_gap_abs=1e-10,tol_feas=1e-10,tol_gap_rel=1e-10)
    return {"degree":degree,"grid":grid,"kappa_numerator":1,"kappa_denominator":2,
            "status":problem.status,"diagnostic_margin":float(margin.value),
            "coefficient_denominator":1000000,
            "cosine_numerators":np.rint(1e6*c.value).astype(int).tolist(),
            "sine_numerators":np.rint(1e6*s.value).astype(int).tolist()}


def main():
    result={"scope":"diagnostic floating-point convex optimization; no certificate",
            "environment":{"python":platform.python_version(),"numpy":np.__version__,
                           "scipy":scipy.__version__,"cvxpy":cp.__version__},
            "amplitudes":{str(n):amplitude(n) for n in range(2,31)},
            "primal":[],"dual":[]}
    output=Path(__file__).with_name("phase_weight_optimization.json")
    for degree in [3,4,6,10,16]:
        row=primal(degree);result["primal"].append(row)
        output.write_text(json.dumps(result,indent=2)+"\n")
        print("primal",degree,row.get("ratio_C_over_b"),flush=True)
    for degree in [3,4,5,6,10,16]:
        row=dual(degree);result["dual"].append(row)
        output.write_text(json.dumps(result,indent=2)+"\n")
        print("dual",degree,row["kappa"],row["dense_check_minimum"],flush=True)
    result["certificate_candidate"]=dual_certificate_candidate()
    output.write_text(json.dumps(result,indent=2)+"\n")
    print("certificate candidate",result["certificate_candidate"],flush=True)


if __name__ == "__main__":
    main()
