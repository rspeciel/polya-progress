#!/usr/bin/env python3
"""Nested exact-boundary spectral tests in the thin family."""
from conformal_spectrum import solve
from pathlib import Path
import json
here=Path(__file__).resolve().parent
out=here/'thin_checks.jsonl'
for r,eta in [(.995,.3),(.995,.6),(.999,.3),(.999,.6)]:
    for nr,ma in [(8,200),(10,300)]:
        rec=solve(r,eta,nr,ma,256,family='legendre')
        with out.open('a') as f:f.write(json.dumps(rec)+'\n')
        print(json.dumps({k:rec[k] for k in ['r','eta','nr','ma','best_rank','best_ratio','elapsed_seconds']}),flush=True)
