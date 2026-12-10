#!/usr/bin/env python3
"""Monotone local repair, reusing only completed interval covers.

Increase two ordinary-cap knot values. All other functions stay identical,
so every previously VERIFIED column remains valid pointwise. Reverify every
column in the sole unresolved group; no partial failed cover is reused.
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
def sha(p): return hashlib.sha256(p.read_bytes()).hexdigest()

def main():
    old_path=HERE/"gradient_candidate.json"
    old=json.loads(old_path.read_text())
    previous=json.loads((HERE/"gradient_verification.json").read_text())
    assert sha(old_path)==previous["certificate_sha256"]
    assert previous["delta"]=="1/8192"
    assert previous["status"]=="unresolved: not a certified witness"
    failed=[r["columns"] for r in previous["runs"] if not r["success"]]
    assert failed==[[24,26]]
    covered=[]
    for run in previous["runs"]:
        if run["success"]:
            receipt=HERE/run["receipt"]
            assert sha(receipt)==run["sha256"]
            assert "VERIFIED delta=1/8192" in receipt.read_text()
            covered.extend(range(run["columns"][0],run["columns"][1]+1))
    d=json.loads(old_path.read_text())
    for i in [26,27]: d["V"][i]+=2**15
    assert all(d[k]==old[k] for k in old if k!="V")
    assert all(a>=b for a,b in zip(d["V"],old["V"]))
    path=HERE/"gradient_repaired.json"
    path.write_text(json.dumps(d)+"\n")
    cost=sum((F((3*i+1)*v[i]+(3*i+2)*v[i+1],3072*2**30)
              for v in [d["V"],d["G"],*d["W"]] for i in range(len(v)-1)),F())
    assert cost-F(previous["cost"])==F(53,16777216)
    coefficient=4*F(8191,8192)/cost
    assert coefficient>F(2198595436544,716879970431)
    source=HERE/"verify_gradient.cpp"
    assert sha(source)==previous["verifier_sha256"]
    record={"status":"monotone repair pending three replacement covers",
            "base_sha256":sha(old_path),"repaired_sha256":sha(path),
            "verifier_sha256":sha(source),"driver_sha256":sha(Path(__file__)),
            "patch":"Add 2^15 to V numerator knots 26 and 27; change nothing else.",
            "cost_increase":"53/16777216","cost":str(cost),"rho":"8191/8192",
            "coefficient":str(coefficient),"coefficient_decimal":float(coefficient),
            "inherited_verified_columns":covered,"new_columns":[24,25,26],
            "base_verification_sha256":sha(HERE/"gradient_verification.json"),
            "flags":previous["flags"],"compiler":previous["compiler"]}
    output=HERE/"gradient_repair_verification.json"
    output.write_text(json.dumps(record,indent=2)+"\n")
    with tempfile.TemporaryDirectory(prefix="polya-gradient-repair-") as directory:
        build=Path(directory);data=build/"input.txt";exe=build/"verifier"
        with data.open("w") as f:
            f.write(f"{len(d['V'])} {len(d['W'])} 33\n")
            for v in [d["V"],d["G"]]:f.write(" ".join(map(str,v))+"\n")
            for (a,b),v in zip(d["kappas"],d["W"]):f.write(f"{a} {b} "+" ".join(map(str,v))+"\n")
            f.write(" ".join(map(str,d["mu"]))+"\n")
        compiler=shutil.which("clang++") or shutil.which("c++")
        subprocess.run([compiler,*record["flags"],str(source),"-o",str(exe)],check=True)
        record["converted_input_sha256"]=sha(data)
        def run(column):
            receipt=HERE/f"gradient_repaired_column_{column}.txt"
            start=time.monotonic()
            with receipt.open("w") as f:
                f.write(f"Repaired certificate SHA256: {sha(path)}\nArguments: 1 8192 55 32 {column} {column}\n")
                f.flush()
                p=subprocess.run([str(exe),str(data),"1","8192","55","32",str(column),str(column)],stdout=f,stderr=subprocess.STDOUT)
                elapsed=time.monotonic()-start
                f.write(f"Exit code: {p.returncode}\nElapsed seconds: {elapsed:.3f}\n")
            success=p.returncode==0 and "VERIFIED delta=1/8192" in receipt.read_text()
            print(f"repaired column {column}: {'PASS' if success else 'UNRESOLVED'} ({elapsed:.1f}s)",flush=True)
            return {"column":column,"success":success,"receipt":receipt.name,"sha256":sha(receipt),"seconds":elapsed}
        with ThreadPoolExecutor(max_workers=3) as executor:
            record["runs"]=list(executor.map(run,[24,25,26]))
    assert sha(path)==record["repaired_sha256"] and sha(source)==record["verifier_sha256"]
    assert sorted(covered+[24,25,26])==list(range(55))
    passed=all(r["success"] for r in record["runs"])
    record["status"]="complete continuum proof by monotone repair" if passed else "repair unresolved; no certificate"
    output.write_text(json.dumps(record,indent=2)+"\n")
    print(record["status"],record["coefficient_decimal"],flush=True)
    assert passed

if __name__=="__main__":main()
