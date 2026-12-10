"""Exact three-variable common-measure relaxation check; no domain model."""
from fractions import Fraction as Q
import json
from pathlib import Path


def main():
    m = 1024
    a = Q(99, 100)
    t = a * Q(22, 25)
    heights = [Q(1), Q(25, 44), Q(52, 165)]
    rho = t * sum(heights)
    moment = t*t * sum(Q(2*k-1, 2)*h for k, h in enumerate(heights, 1))
    assert moment == a*rho
    assert rho == Q(41019, 25000)
    assert rho < 2*a
    assert 3*t < 8192 and Q(1, 8192) < a < 2
    assert all(0 <= h <= 1 and k*t*h <= a for k,h in enumerate(heights, 1))
    # Row moment constraint is -7*x1+4*x2+15*x3 = 0.
    assert -7*heights[0]+4*heights[1]+15*heights[2] == 0
    # Dual bound sum x = (22/15)x1+(11/15)x2 <= 113/60.
    assert sum(heights) == Q(113, 60)
    assert Q(22,15) + Q(11,15)*Q(25,44) == Q(113,60)
    f = 1/(1+a**m)
    c_upper = 1+Q(2,m*m)
    gap_lower = rho*f-c_upper
    assert gap_lower > Q(16,25) - Q(1,1000)  # 0.639
    assert gap_lower > Q(3,2000)
    scaled_rho = Q(11,10)
    scale_factor = scaled_rho/rho
    scaled_gap_lower = scaled_rho*f-c_upper
    assert 0 < scale_factor < 1 and scaled_gap_lower > Q(99,1000)
    recorded_coefficient = Q(6596868440064,2150618428331)
    assert 4*a/scaled_rho == Q(18,5) > recorded_coefficient
    data = {
        'status':'exact feasible and optimal point for the specified three-step scalar relaxation; not a domain realization',
        'order':m, 'a':str(a), 'interval_length':str(t),
        'heights':[str(v) for v in heights],
        'normalized_retained_mass':str(rho),
        'row_first_moment':str(moment),
        'optimal_sum_heights':str(sum(heights)),
        'trace_gap_lower_decimal':float(gap_lower),
        'certified_trace_gap_greater_than':'639/1000',
        'target_error':'3/2000',
        'scaled_profile_factor':str(scale_factor),
        'scaled_normalized_retained_mass':str(scaled_rho),
        'scaled_profile_gap_greater_than':'99/1000',
        'scaled_profile_retained_coefficient':str(4*a/scaled_rho),
        'scaled_profile_passes_recorded_coefficient':True,
        'ratio_to_target_error_lower_decimal':float(gap_lower/Q(3,2000)),
        'checks':'all decisions use Fraction comparisons; decimals are diagnostics'
    }
    target=Path(__file__).with_suffix('.json')
    target.write_text(json.dumps(data, indent=2)+'\n')
    print(json.dumps(data, indent=2))

if __name__ == '__main__':
    main()
