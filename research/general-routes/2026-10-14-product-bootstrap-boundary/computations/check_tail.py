#!/usr/bin/env python3
"""Diagnostic checks of product heat tails; standard Python only.

Exact sine coefficients and exact limiting constants are used. Printed
decimal approximations are diagnostics, not interval certificates.
"""
import json
import math
from pathlib import Path

PI = math.pi


def sine_square_coefficient(n):
    """<v_1^2,v_n> on (0,pi), v_n=sqrt(2/pi) sin(nx)."""
    if n % 2 == 0:
        return 0.0
    return -8 * math.sqrt(2 / PI) / (PI * n * (n * n - 4))


def interval_resolvent(s):
    """Exact sum sum_n n^6 c_n^2/(n^2+s)."""
    return (
        32 / PI**2 * s**1.5 / (s + 4)**2
        * math.tanh(PI * math.sqrt(s) / 2)
        + 32 / (PI * (s + 4))
    )


def rectangle_heat(t):
    """u_11^2 on (0,pi)^2; use product factorization of heat moments."""
    upper = math.ceil(math.sqrt(45 / t))
    moments = []
    for power in range(4):
        moments.append(math.fsum(
            n**(2 * power) * sine_square_coefficient(n)**2
            * math.exp(-t * n * n)
            for n in range(1, upper + 1, 2)
        ))
    a0, a1, a2, a3 = moments
    k = 2 * a2 * a0 + 2 * a1 * a1
    derivative_magnitude = 2 * a3 * a0 + 6 * a2 * a1
    return {
        't': t,
        'largest_one_dimensional_frequency': upper,
        'heat_loss_over_sqrt_t': (32 / PI**2 - k) / math.sqrt(t),
        'sqrt_t_times_third_heat_moment': math.sqrt(t) * derivative_magnitude,
    }


def main():
    boundary_p4 = 24 / PI**3
    output = {
        'status': 'floating-point diagnostic, not a rigorous certificate',
        'rectangle': {
            'domain': '(0,pi)^2',
            'product': 'u_11^2, u_11=(2/pi)sin(x)sin(y)',
            'integral_boundary_p4': boundary_p4,
            'predicted_heat_loss_limit': 8 / math.sqrt(PI) * boundary_p4,
            'predicted_third_heat_moment_limit': 4 / math.sqrt(PI) * boundary_p4,
            'rows': [rectangle_heat(10.0**(-j)) for j in range(2, 9)],
        },
        'interval_resolvent': {
            'domain': '(0,pi)',
            'predicted_sqrt_s_R_limit': 32 / PI**2,
            'predicted_s_R_minus_leading_limit': 32 / PI,
            'rows': [
                {
                    's': 10.0**j,
                    'sqrt_s_R': math.sqrt(10.0**j) * interval_resolvent(10.0**j),
                    's_R_minus_leading': 10.0**j * (
                        interval_resolvent(10.0**j)
                        - 32 / PI**2 / math.sqrt(10.0**j)
                    ),
                }
                for j in range(2, 9)
            ],
        },
        'interval_critical_moments': [
            {
                'frequency_cutoff': upper,
                'critical_moment_over_log_lambda_cutoff': math.fsum(
                    n**5 * sine_square_coefficient(n)**2
                    for n in range(1, upper + 1, 2)
                ) / math.log(upper**2),
                'third_moment_over_sqrt_lambda_cutoff': math.fsum(
                    n**6 * sine_square_coefficient(n)**2
                    for n in range(1, upper + 1, 2)
                ) / upper,
            }
            for upper in [100, 1000, 10000, 100000]
        ],
        'predicted_interval_critical_log_coefficient': 32 / PI**3,
        'predicted_interval_third_moment_sqrt_coefficient': 64 / PI**3,
    }
    target = Path(__file__).with_name('tail_checks.json')
    target.write_text(json.dumps(output, indent=2) + '\n')
    print(json.dumps(output, indent=2))


if __name__ == '__main__':
    main()
