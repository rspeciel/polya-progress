#!/usr/bin/env python3
"""Exact bookkeeping and complete partitioned interval verification.

The gradient candidate is not accepted unless EVERY requested column passes.
Compilation and converted input live only in an automatically removed temp dir.
"""
from concurrent.futures import ThreadPoolExecutor
from fractions import Fraction as F
import hashlib
import json
from pathlib import Path
import shutil
import subprocess
import tempfile
import time

HERE=Path(__file__).resolve().parent


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    path=HERE/"gradient_candidate.json"
    source=HERE/"verify_gradient.cpp"
    d=json.loads(path.read_text())
    assert (d["scale"],d["h_num"],d["h_den"],d["hs_num"],d["hs_den"])==(30,1,32,1,32)
    n=len(d["V"])
    assert len(d["G"])==n and len(d["mu"])==33 and len(d["W"])==len(d["kappas"])
    compact=[d["V"],d["G"],*d["W"]]
    assert all(len(v)==n and v[-1]==0 for v in compact)
    assert all(type(x) is int and 0<=x<2**52 for v in [*compact,d["mu"]] for x in v)
    assert min(d["mu"])>0
    for a,b in d["kappas"]:
        assert type(a) is int and type(b) is int and 0<b<=256 and b&(b-1)==0 and abs(a)<=16*b
    costs=[sum((F((3*i+1)*v[i]+(3*i+2)*v[i+1],3072*2**30) for i in range(n-1)),F()) for v in compact]
    cost=sum(costs,F())
    delta=F(1,8192)
    coefficient=4*(1-delta)/cost
    old=F(2198486384640,716879970431)
    tightened=F(2198595436544,716879970431)
    assert coefficient>tightened
    far=F(min(d["mu"]),2**30)*(F(55,32)**2-1)-1
    assert far>=-delta
    intervals=[(i,min(i+2,54)) for i in range(0,55,3)]
    assert [j for a,b in intervals for j in range(a,b+1)]==list(range(55))
    compiler=shutil.which("clang++") or shutil.which("c++")
    flags=["-O2","-std=c++17","-frounding-math","-fno-fast-math","-ffp-contract=off"]
    record={"status":"pending continuum verification", "certificate_sha256":sha(path),
            "verifier_sha256":sha(source),"driver_sha256":sha(Path(__file__)),
            "cost":str(cost),"V_cost":str(costs[0]),"G_cost":str(costs[1]),"W_cost":str(sum(costs[2:],F())),
            "delta":str(delta),"rho":str(1-delta),"coefficient":str(coefficient),
            "coefficient_decimal":float(coefficient),"old_coefficient":str(old),
            "gain_over_old":str(coefficient-old),"gain_over_tightened":str(coefficient-tightened),
            "far_field_exact_lower_bound":str(far),"columns":intervals,"flags":flags,
            "compiler":subprocess.check_output([compiler,"--version"],text=True)}
    output=HERE/"gradient_verification.json"
    output.write_text(json.dumps(record,indent=2)+"\n")
    with tempfile.TemporaryDirectory(prefix="polya-gradient-verify-") as temporary:
        build=Path(temporary)
        data=build/"input.txt"
        with data.open("w") as f:
            f.write(f"{n} {len(d['W'])} 33\n")
            for v in [d["V"],d["G"]]: f.write(" ".join(map(str,v))+"\n")
            for (a,b),v in zip(d["kappas"],d["W"]): f.write(f"{a} {b} "+" ".join(map(str,v))+"\n")
            f.write(" ".join(map(str,d["mu"]))+"\n")
        record["converted_input_sha256"]=sha(data)
        exe=build/"verify_gradient"
        subprocess.run([compiler,*flags,str(source),"-o",str(exe)],check=True)
        def run(columns):
            a,b=columns
            receipt=HERE/f"gradient_columns_{a:02d}_{b:02d}.txt"
            started=time.monotonic()
            with receipt.open("w") as f:
                f.write(f"Certificate SHA256: {record['certificate_sha256']}\nVerifier SHA256: {record['verifier_sha256']}\n")
                f.write(f"Arguments: 1 8192 55 32 {a} {b}\n")
                f.flush()
                process=subprocess.run([str(exe),str(data),"1","8192","55","32",str(a),str(b)],stdout=f,stderr=subprocess.STDOUT)
                elapsed=time.monotonic()-started
                f.write(f"Exit code: {process.returncode}\nElapsed seconds: {elapsed:.3f}\n")
            success=process.returncode==0 and "VERIFIED delta=1/8192" in receipt.read_text()
            print(f"columns {a}-{b}: {'PASS' if success else 'UNRESOLVED'} ({elapsed:.1f}s)",flush=True)
            return {"columns":[a,b],"success":success,"receipt":receipt.name,"sha256":sha(receipt),"seconds":elapsed}
        with ThreadPoolExecutor(max_workers=4) as executor:
            record["runs"]=list(executor.map(run,intervals))
    assert sha(path)==record["certificate_sha256"] and sha(source)==record["verifier_sha256"]
    record["status"]="complete continuum verification passed" if all(r["success"] for r in record["runs"]) else "unresolved: not a certified witness"
    output.write_text(json.dumps(record,indent=2)+"\n")
    print(record["status"],"coefficient",record["coefficient_decimal"],flush=True)
    assert all(r["success"] for r in record["runs"])


if __name__=="__main__":
    main()
