"""Certify degree-six positive moments with all n<=6 orbit relations."""
import json
from pathlib import Path
from flint import arb, acb, ctx

ctx.prec = 192
pi, rho, ii = arb.pi(), arb(3)/4, acb(0, 1)
shift_plus = acb(1, 1)/arb(2).sqrt()
shift_minus = shift_plus.conjugate()
poisson = [rho/2*(2*ii/pi)**n for n in range(7)]
u2, u3 = poisson[2]-ii*rho/(2*pi), poisson[3]-ii*rho/(3*pi)
B2, B3 = (pi/2).sqrt(), (2*pi/arb(3).sqrt()).sqrt()

D2, D3 = -4*pi*ii*u2/B2, 6*pi*ii*u3/B3
assert abs(D2) < 2 and abs(D3) < 2
S2 = -ii*D2/abs(D2)*(4-abs(D2)**2).sqrt()
S3 = ii*D3/abs(D3)*(4-abs(D3)**2).sqrt()
z2p, z2m = (S2+D2)/2, (S2-D2)/2
z3p, z3m = (S3+D3)/2, (S3-D3)/2

# Positive-real lifts to the primitive length 2, and triangle length 3sqrt(3).
Qp, Qm = (shift_minus*z2p).sqrt(), (shift_minus*z2m).sqrt()
Yp, Ym = shift_plus*z3p, shift_plus*z3m
assert Qp.real > 0 and Qm.real > 0

# n=4: retain the exact square of the n=2 diameter phase.
B4s, B4d = (pi/arb(2).sqrt()).sqrt(), pi.sqrt()/2
u4 = poisson[4]-ii*rho/(4*pi)
diam4 = B4d*shift_plus*(Qp**4-Qm**4)/(8*pi*ii)
residual4 = u4-diam4
slack4 = B4s/(4*pi)-abs(residual4)
assert slack4 > 0

# n=5: set the length-10sin(pi/5) endpoint phases equal; use the
# independent length-10sin(2pi/5) phase difference for the entire correction.
sin_two_fifths = (10+2*arb(5).sqrt()).sqrt()/4
B52 = 2*(pi*sin_two_fifths/5).sqrt()
u5 = poisson[5]-ii*rho/(5*pi)
slack5 = B52/(5*pi)-abs(u5)
assert slack5 > 0

# n=6 has no new independent orbit phase:
# lengths 6, 6sqrt(3), 12 are Q^3, Y^2, Q^6, respectively.
B61, B62, B63 = (pi/3).sqrt(), (pi/arb(3).sqrt()).sqrt(), (pi/6).sqrt()
T6p = -shift_plus*(B61*Qp**3+B62*Yp**2+B63*Qp**6)
T6m = -shift_plus*(B61*Qm**3+B62*Ym**2+B63*Qm**6)
c6 = ii*rho/(6*pi)+(T6p-T6m)/(12*pi*ii)
error6 = c6-poisson[6]
minimum = rho*(pi-2)/(2*(pi+2))
certified_margin = minimum-abs(error6)
assert certified_margin > arb(26)/1000

receipt = {
    "status": "Arb certificate of a positive degree-six Toeplitz completion with all orbit relations",
    "precision_bits": 192,
    "rho": "3/4",
    "diameter_branch": "-i D2/abs(D2)*sqrt(4-abs(D2)^2)",
    "triangle_branch": "+i D3/abs(D3)*sqrt(4-abs(D3)^2)",
    "primitive_Q_plus": str(Qp),
    "primitive_Q_minus": str(Qm),
    "primitive_Y_plus": str(Yp),
    "primitive_Y_minus": str(Ym),
    "fourth_square_orbit_slack": str(slack4),
    "fifth_long_orbit_slack": str(slack5),
    "sixth_orbit_amplitudes": [str(B61), str(B62), str(B63)],
    "actual_sixth_moment": str(c6),
    "poisson_sixth_moment": str(poisson[6]),
    "sixth_moment_difference": str(error6),
    "sixth_difference_modulus": str(abs(error6)),
    "poisson_minimum": str(minimum),
    "certified_uniform_positive_margin": str(certified_margin),
    "proved_margin_lower_bound": "26/1000",
}
Path(__file__).with_name("degree_six_receipt.json").write_text(
    json.dumps(receipt, indent=2)+"\n"
)
print(json.dumps(receipt, indent=2))
