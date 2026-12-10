"""Compare signed rational witness and adjacent two-charge block whitening.

Reads the already retained floating diagnostic; creates only its own JSON.
No new eigenvalue solver or external dependency. All conclusions are diagnostic.
"""
import json
import math
from pathlib import Path
import statistics
import ctypes
from fractions import Fraction

BASE = Path(__file__).parent
data = json.loads((BASE/"coherence_scaling.json").read_text())
lib=ctypes.CDLL(None)
for name in ("j0","y0"):
    f=getattr(lib,name)
    f.argtypes=(ctypes.c_double,)
    f.restype=ctypes.c_double


def product(a,b):
    return [[sum(a[i][k]*b[k][j] for k in range(2)) for j in range(2)] for i in range(2)]


def block_whitening(eigenvalues):
    m=len(eigenvalues)
    if m%2:
        return {"applicable":False,"reason":"odd number of channels"}
    row=[sum(eigenvalues[k]*math.cos(2*math.pi*k*s/m) for k in range(m))/m for s in range(m)]
    a,b=row[0],row[1]
    if max(a+b,a-b)>=0:
        return {"applicable":False,"reason":"adjacent principal block is not negative definite",
                "pair_eigenvalues":[a+b,a-b]}
    determinant=a*a-b*b
    inverse=[[-a/determinant,b/determinant],[b/determinant,-a/determinant]]
    trace_square=0.0
    for bi in range(m//2):
        for bj in range(m//2):
            qij=[[row[(2*bi+i-2*bj-j)%m] for j in range(2)] for i in range(2)]
            qji=[[qij[j][i] for j in range(2)] for i in range(2)]
            z=product(product(product(inverse,qij),inverse),qji)
            trace_square+=z[0][0]+z[1][1]
    value=m*m/trace_square
    return {"applicable":True,"pair_eigenvalues":[a+b,a-b],
            "block_coherence_raw":value,"block_coherence_bound":math.ceil(value),
            "normalized_trace_square":trace_square}


def refinements(row):
    e=row["four_times_eigenvalues"]
    tau=statistics.median(map(abs,e))
    score=-sum(2*tau*x/(x*x+tau*tau) for x in e)
    target=row["required_index_weak"]
    scaled_radius=float(Fraction(row["r"])*Fraction(row["t"]))
    self_tau=abs(lib.j0(scaled_radius)*lib.y0(scaled_radius))
    self_score=-sum(2*self_tau*x/(x*x+self_tau*self_tau) for x in e)
    result={"m":row["m"],"r":row["r"],"R":row["R"],"t":row["t"],
      "target":target,"compressed_inertia":row["negative_compressed_eigenvalues"],
      "scalar_coherence":row["coherence_integer_bound"],
      "rational_tau_for_four_Q":tau,"rational_score":score,
      "rational_bound":math.ceil(max(0,score)),
      "free_self_energy_tau":self_tau,"self_energy_rational_score":self_score,
      "self_energy_rational_bound":math.ceil(max(0,self_score)),
      "operator_norm_error_allowance_for_target":max(0,(score-(target-1))*tau/(2*len(e))) if target else None}
    result["two_channel_blocks"]=block_whitening(e)
    return result


selected=[refinements(row) for row in data["selected_cases"]+data["growing_family"] if row]
usable=[r for r in data["all_records"] if r["required_index_weak"]>=2
        and r["four_times_diagonal"]<0 and r["disk_energy_distance"]>0.25
        and r["hole_energy_distance"]>0.01]
scores=[]
for row in usable:
    e=row["four_times_eigenvalues"]; tau=statistics.median(map(abs,e))
    value=-sum(2*tau*x/(x*x+tau*tau) for x in e)
    scores.append((row,math.ceil(max(0,value))))
report={"status":"floating diagnostics, with separate exact rational-witness lemma in DEEPENING.md",
        "summary":{"usable_cases":len(usable),
                   "rational_witness_meets_target":sum(b>=r["required_index_weak"] for r,b in scores),
                   "scalar_coherence_meets_target":sum(r["coherence_integer_bound"]>=r["required_index_weak"] for r,b in scores),
                   "rational_rescues_coherence_failure":sum(b>=r["required_index_weak"]>r["coherence_integer_bound"] for r,b in scores),
                   "rational_fails_where_compression_succeeds":sum(b<r["required_index_weak"]<=r["negative_compressed_eigenvalues"] for r,b in scores)},
        "cases":selected,
        "limits":["Median choice of tau is a diagnostic selection, not a geometric theorem.",
                  "Error allowance is conditional on a rigorously established operator norm error.",
                  "Adjacent block whitening retains all off-block entries in its moment calculation.",
                  "Positive or indefinite principal blocks cannot be whitened as negative blocks."]}
(BASE/"coherence_refinements.json").write_text(json.dumps(report,indent=2)+"\n")
print(json.dumps(report,indent=2))
