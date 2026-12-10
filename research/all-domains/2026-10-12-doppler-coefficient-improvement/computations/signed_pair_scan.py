#!/usr/bin/env python3
"""Diagnostic signed-pair perturbations; no continuum certification.

The negative weight is -eta*c*A_i*hat_i(v).  The positive weight is
eta*((v-2*kappa)/v)**3*A_i*hat_i(v-2*kappa).  Since eta*c<=1, their
aggregate with the original nonnegative weights plus the gradient weight
remains nonnegative, with A_i the knot sum of those two budgets.
The pair kernel is nonnegative at every q>0,s>=1 provided
(1-c)**2 >= 4*kappa**2*c.  These exact analytic conditions do not
certify the low-cut pointwise inequality checked numerically here.
"""
import argparse
import hashlib
import json
import math
from pathlib import Path
import sys
import time

sys.dont_write_bytecode = True
import numpy as np
from scipy.integrate import quad
from scipy.optimize import minimize

HERE = Path(__file__).resolve().parent
OWNER = HERE.parents[1] / "2026-10-02-doppler-frames"


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--source", default=str(OWNER / "certificate/doppler_certificate.json"))
    parser.add_argument("--label", default="original")
    args = parser.parse_args()
    source_bytes = Path(args.source).read_bytes()
    raw = json.loads(source_bytes)
    source_sha256 = hashlib.sha256(source_bytes).hexdigest()
    scale = 2 ** raw["scale"]
    h = raw["h_num"] / raw["h_den"]
    hs = raw["hs_num"] / raw["hs_den"]
    V = np.array(raw["V"], dtype=float) / scale
    W = np.array(raw["W"], dtype=float) / scale
    G = np.array(raw.get("G", [0] * len(V)), dtype=float) / scale
    mu = np.array(raw["mu"], dtype=float) / scale
    knots = np.arange(len(V)) * h
    sk = np.arange(len(mu)) * hs
    kappas = [a / b for a, b in raw["kappas"]]
    total = W.sum(axis=0)
    available = total + G
    cost = float(np.trapezoid(2 * knots * (V + G + total), knots))
    # Exact integral of 2q times each PL function, not trapezoid of product.
    def pl_cost(v):
        return sum(h * ((2 * knots[i] + knots[i+1]) * v[i]
                        + (knots[i] + 2 * knots[i+1]) * v[i+1]) / 3
                   for i in range(len(v)-1))
    cost = float(pl_cost(V) + pl_cost(G) + pl_cost(total))

    def base(q, s):
        q = np.asarray(q)
        s = np.asarray(s)
        result = np.interp(q, knots, V, left=0, right=0) - 1
        result = result + (q*q/(s*s)) * np.interp(q, knots, G, left=0, right=0)
        result = result + np.interp(s, sk, mu) * (q*q-s*s)
        for kap, weight in zip(kappas, W):
            if not np.any(weight):
                continue
            a = np.sqrt(kap*kap+s*s)
            if kap >= 0:
                B = a+kap
                Bp = s*s/B
            else:
                Bp = a-kap
                B = s*s/Bp
            def g(t):
                return np.maximum(t, 0)**3 * np.interp(t, knots, weight, left=0, right=0)
            result = result + (g(q+B)+g(B-q))/(2*q*a*B) + g(q-Bp)/(2*q*a*Bp)
        return result

    def phi(t, center, height):
        return np.maximum(t, 0)**3 * height * np.maximum(0, 1-np.abs(t-center)/h)

    def pair(q, s, k, c, center, height):
        a = np.sqrt(k*k+s*s)
        alpha = ((1-c)*a-(1+c)*k)/(s*s)
        beta = ((1-c)*a+(1+c)*k)/(s*s)
        return (alpha*(phi(q+a-k, center, height)+phi(a-q-k, center, height))
                + beta*phi(q-a-k, center, height))/(2*q*a)

    qv = np.unique(np.r_[np.geomspace(1e-5, 1/32, 32), np.arange(1, 769)/384])
    sv = np.unique(np.r_[np.geomspace(1e-6, 1/256, 24), np.arange(1, 385)/384])
    q, s = np.meshgrid(qv, sv, indexing="ij")
    q, s = q.ravel(), s.ravel()
    q = np.r_[q, 57/56]
    s = np.r_[s, math.sqrt(22185)/224]
    baseline = base(q, s)
    print(json.dumps({"baseline_cost":cost,"grid_min":float(baseline.min()),
                      "points":len(q),"source":args.source}), flush=True)
    candidates = []
    started = time.monotonic()
    for k in [1/128, 1/64, 1/32, 1/16, 1/8, 1/4, 1/2]:
        cmax = (math.sqrt(1+k*k)-k)**2
        cs = sorted(set([c for c in [.4,.6,.75,.8,.85,.9,.95,63/64] if c<=cmax]
                        + [math.floor(cmax*1024)/1024]))
        for c in cs:
            for i in range(1, min(len(total)-1, 65)):
                if available[i] == 0:
                    continue
                center = i*h
                height = float(available[i])
                dc = 2*quad(lambda t:float(phi(t,center,height))*((t+2*k)**(-2)-c*t**(-2)),
                            center-h,center+h,points=[center],epsabs=1e-14)[0]
                if dc >= 0:
                    continue
                shift = pair(q,s,k,c,center,height)
                for eta in [.05,.1,.25,.5,1,1/c]:
                    values = baseline+eta*shift
                    lowest = float(values.min())
                    coefficient = 4*(1+lowest)/(cost+eta*dc)
                    candidates.append({"kappa":k,"c":c,"hat_index":i,"hat_height":height,
                        "eta":eta,"cost_delta":eta*dc,"grid_min":lowest,
                        "diagnostic_coefficient":coefficient,
                        "grid_point":[float(q[values.argmin()]),float(s[values.argmin()])]})
        print(json.dumps({"completed_kappa":k,"candidates":len(candidates),
                          "seconds":time.monotonic()-started}),flush=True)
    candidates.sort(key=lambda a:-a["diagnostic_coefficient"])
    unique=[]
    seen=set()
    for item in candidates:
        key=tuple(item[n] for n in ["kappa","c","hat_index"])
        if key not in seen:
            seen.add(key); unique.append(item)
        if len(unique)==8:
            break
    for item in unique:
        k,c,center,height,eta=(item["kappa"],item["c"],item["hat_index"]*h,
                              item["hat_height"],item["eta"])
        values=baseline+eta*pair(q,s,k,c,center,height)
        indices=np.argsort(values)[:5]
        starts=[[q[j],s[j]] for j in indices]+[[57/56,math.sqrt(22185)/224]]
        def residual(x):
            if not (1e-7<=x[0]<=2 and 1e-7<=x[1]<=1):
                return 1e6
            return float(base(*x)+eta*pair(*x,k,c,center,height))
        local=[]
        for initial in starts:
            opt=minimize(residual,initial,method="Nelder-Mead",
                         options={"maxiter":250,"xatol":1e-11,"fatol":1e-12})
            local.append((float(opt.fun),float(opt.x[0]),float(opt.x[1])))
        local.sort()
        item["local_min"]=local[0][0]
        item["local_point"]=list(local[0][1:])
        item["local_diagnostic_coefficient"]=4*(1+local[0][0])/(cost+item["cost_delta"])
        print(json.dumps(item),flush=True)
    output={"status":"diagnostic only; no continuum certificate", "source":args.source,
            "source_sha256":source_sha256,"baseline_cost":cost,
            "baseline_grid_min":float(baseline.min()),"best_grid":candidates[:40],
            "locally_refined":unique}
    (HERE/("signed_pair_"+args.label+".json")).write_text(json.dumps(output,indent=2)+"\n")


if __name__ == "__main__":
    main()
