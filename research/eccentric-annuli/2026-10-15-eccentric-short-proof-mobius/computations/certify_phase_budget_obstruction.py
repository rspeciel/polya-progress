"""Arb certificate for C_abs(w) >= b(w)/2 for every phase probability density.

The check certifies a rational trigonometric majorant and its nine amplitude
bounds. It does not certify the Bessel stationary-phase asymptotic expansion.
Requires python-flint==0.6.0. Run with assertions enabled.
"""

from pathlib import Path
import hashlib
import json
from flint import arb, fmpq, ctx
import flint


def main():
    assert __debug__, "Run with assertions enabled"
    ctx.prec=128
    here=Path(__file__).resolve().parent
    candidate=json.loads((here/"phase_weight_optimization.json").read_text())["certificate_candidate"]
    denominator=candidate["coefficient_denominator"]
    cosine=[arb(fmpq(n,denominator)) for n in candidate["cosine_numerators"]]
    sine=[arb(fmpq(n,denominator)) for n in candidate["sine_numerators"]]
    pi=arb.pi()
    amplitude_checks=[]
    for j,n in enumerate(range(2,candidate["degree"]+1)):
        interior=sum(((pi*k/n).sin().sqrt() for k in range(1,(n+1)//2)),arb(0))
        endpoint=arb(fmpq(1,2)) if n%2==0 else arb(0)
        budget=2*(interior+endpoint)/(pi.sqrt()*n*arb(n).sqrt())
        used=(cosine[j]**2+sine[j]**2).sqrt()
        slack=budget-used
        assert slack>0,(n,slack)
        amplitude_checks.append({"harmonic":n,"budget":str(budget),"used":str(used),"slack":str(slack)})
    subdivisions=4096
    least_lower=None
    for j in range(subdivisions):
        alpha=arb(fmpq(2*j+1,2*subdivisions), fmpq(1,2*subdivisions))
        value=arb(0)
        for ell,n in enumerate(range(2,candidate["degree"]+1)):
            theta=2*pi*n*alpha
            value += cosine[ell]*theta.cos()+sine[ell]*theta.sin()
        # f(alpha) - (2 alpha - 3/2)/2.
        residual=value-alpha+arb(fmpq(3,4))
        assert residual>arb(fmpq(1,100)),(j,residual)
        lower=residual.lower()
        if least_lower is None or lower<least_lower:
            least_lower=lower
    receipt={"status":"PASS","scope":"rigorous trigonometric majorant; stationary-phase input not certified",
             "python_flint":flint.__version__,"precision_bits":ctx.prec,"subdivisions":subdivisions,
             "candidate":candidate,"amplitude_checks":amplitude_checks,
             "certified_rational_residual_lower_bound":"1/100",
             "uniform_residual_lower_bound":str(least_lower),
             "checker_sha256":hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
             "candidate_sha256":hashlib.sha256(json.dumps(candidate,sort_keys=True).encode()).hexdigest()}
    out=here/"phase_budget_obstruction_certificate.json"
    out.write_text(json.dumps(receipt,indent=2)+"\n")
    print(json.dumps({"status":"PASS","uniform_residual_lower_bound":str(least_lower),
                      "amplitude_checks":len(amplitude_checks),"intervals":subdivisions},indent=2))


if __name__=="__main__":
    main()
