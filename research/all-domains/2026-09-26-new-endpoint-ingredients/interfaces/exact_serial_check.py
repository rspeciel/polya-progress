#!/usr/bin/env python3
"""Exact integer replay of the serial-rectangle spectral/index counts.

The analytic DtN and infinite-tail proof is RESULT.md. No floating spectrum
or interval approximation is used here. All thresholds are divided by pi^2.
"""
from fractions import Fraction
import json
from math import isqrt
from pathlib import Path

records=[]
for M in (1,2,3,10,100,1000):
    width=6*M
    full_count=sum(m*m<5*M*M for m in range(1,3*M+1))
    block_negative_count=sum(Fraction(1,4)-Fraction(m*m,width*width)>Fraction(1,9)
                             for m in range(1,3*M+1))
    assert isqrt(5*M*M)**2!=5*M*M
    assert full_count==block_negative_count==isqrt(5*M*M)
    assert full_count>=2*M
    one_piece_ground=Fraction(1)+Fraction(1,width*width)
    two_piece_ground=Fraction(1,4)+Fraction(1,width*width)
    assert one_piece_ground>Fraction(1,4)
    assert two_piece_ground>Fraction(1,4)
    # A rational lower area budget follows from pi>3.
    budget_lower=Fraction(27*M,8)
    assert full_count<budget_lower
    records.append({"M":M,"width":width,"energy_over_pi_squared":"1/4",
        "single_piece_count":0,"isolated_pair_count":0,
        "isolated_pair_negative_index":0,"full_negative_index":full_count,
        "full_rectangle_strict_count":full_count,
        "rational_lower_area_budget":str(budget_lower),
        "adjacency_graph":"P_3","cycle_rank":0,"Euler_characteristic":1})
result={"status":"PASS","arithmetic":"exact Python integers and Fraction",
        "scope":"Finite sample replay of exact family formula proved for every positive integer M in RESULT.md",
        "records":records}
output=json.dumps(result,indent=2)+"\n"
(Path(__file__).resolve().parent/"serial_check.json").write_text(output)
print(output,end="")
