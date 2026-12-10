"""Certify the degree-four Poisson completion with its exact orbit relation."""
import json
from pathlib import Path
from flint import arb, acb, ctx

ctx.prec = 192
pi = arb.pi()
rho = arb(3)/4
ii = acb(0, 1)
B2 = (pi/2).sqrt()
B4_square = (pi/arb(2).sqrt()).sqrt()
B4_diameter = pi.sqrt()/2
u2 = acb(-2*rho/pi**2, -rho/(2*pi))
u3 = acb(0, -rho*(4/pi**3+1/(3*pi)))
u4 = acb(8*rho/pi**4, -rho/(4*pi))

# The n=2 shell coefficient is -B2*(z_plus-z_minus)/(4*pi*i).
D = -4*pi*ii*u2/B2
size_D = abs(D)
assert size_D < 2
S = -ii*D/size_D*(4-size_D**2).sqrt()
z_plus, z_minus = (S+D)/2, (S-D)/2
assert (abs(z_plus)-1).contains(0)
assert (abs(z_minus)-1).contains(0)

# e^{i(8t+pi/4)} = e^{-i*pi/4} (e^{i(4t+pi/4)})^2.
phase_shift = acb(1, -1)/arb(2).sqrt()
diameter_correction = B4_diameter*phase_shift*(z_plus**2-z_minus**2)/(8*pi*ii)
residual = u4-diameter_correction
square_radius = B4_square/(4*pi)
slack = square_radius-abs(residual)
assert slack > 0

# The remaining square-orbit phase difference also lies strictly inside
# the disk of differences of two unit complex numbers.
square_difference = 8*pi*ii*residual/B4_square
assert abs(square_difference) < 2
B3 = (2*pi/arb(3).sqrt()).sqrt()
assert abs(u3) < B3/(3*pi)

receipt = {
    "status": "Arb interval certificate for a constrained degree-four moment completion",
    "precision_bits": 192,
    "rho": "3/4",
    "B4_square": str(B4_square),
    "B4_diameter": str(B4_diameter),
    "diameter_phase_relation": "z4_diameter = exp(-i*pi/4)*z2^2",
    "D": str(D),
    "abs_D": str(size_D),
    "sum_branch": "S = -i*D/abs(D)*sqrt(4-abs(D)^2)",
    "z_plus": str(z_plus),
    "z_minus": str(z_minus),
    "fourth_poisson_correction": str(u4),
    "fourth_diameter_correction": str(diameter_correction),
    "required_square_correction": str(residual),
    "required_square_correction_modulus": str(abs(residual)),
    "available_square_radius": str(square_radius),
    "certified_square_slack": str(slack),
    "required_square_phase_difference": str(square_difference),
    "required_square_phase_difference_modulus": str(abs(square_difference)),
    "uniform_positive_poisson_margin": str(rho*(pi-2)/(2*(pi+2))),
}
Path(__file__).with_name("degree_four_receipt.json").write_text(
    json.dumps(receipt, indent=2)+"\n"
)
print(json.dumps(receipt, indent=2))
