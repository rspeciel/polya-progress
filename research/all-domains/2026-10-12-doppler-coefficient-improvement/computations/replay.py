#!/usr/bin/env python3
"""Replay the sharper threshold with both retained C++ interval verifiers.

Uses the unchanged October 2 witness. All build products are temporary;
exact arithmetic, commands, hashes, and complete execution receipts persist.
Run from any directory with Python 3 and a C++17 compiler.
"""
import concurrent.futures
from fractions import Fraction
import hashlib
import json
from pathlib import Path
import platform
import shutil
import subprocess
import tempfile
import time

HERE = Path(__file__).resolve().parent
OWNER = HERE.parents[1] / "2026-10-02-doppler-frames"
EXPECTED = "d393ca93a9dfb37786d0386edc7a6896309f2dd901606d91bdd85a220313b2a7"


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    certificate = OWNER / "certificate/doppler_certificate.json"
    assert digest(certificate) == EXPECTED
    d = json.loads(certificate.read_text())
    assert (d["scale"], d["h_num"], d["h_den"], d["hs_num"], d["hs_den"]) == (30, 1, 32, 1, 32)
    assert len(d["V"]) == 209 and len(d["mu"]) == 33
    assert len(d["W"]) == len(d["kappas"]) == 57
    for values in [d["V"], *d["W"], d["mu"]]:
        assert all(type(x) is int and 0 <= x < 2**53 for x in values)
    for values in [d["V"], *d["W"]]:
        assert len(values) == 209 and values[-1] == 0
    assert [Fraction(a, b) for a, b in d["kappas"]] == [Fraction(j, 8) for j in range(-28, 29)]
    cost = sum(Fraction((3*i+1)*v[i] + (3*i+2)*v[i+1], 3072*2**30)
               for v in [d["V"], *d["W"]] for i in range(208))
    assert cost == Fraction(716879970431, 549755813888)
    delta = Fraction(51, 262144)
    rho = 1-delta
    mumin = Fraction(min(d["mu"]), 2**30)
    far = mumin*(Fraction(55, 32)**2-1)-1
    assert far > 0
    coefficient = 4*rho/cost
    old = Fraction(2198486384640, 716879970431)
    assert coefficient > old
    compiler = shutil.which("clang++") or shutil.which("c++")
    assert compiler
    record = {
        "certificate_sha256": digest(certificate), "cost": str(cost),
        "delta": str(delta), "rho": str(rho), "mu_min": str(mumin),
        "far_field_lower_bound": str(far), "coefficient": str(coefficient),
        "coefficient_decimal": float(coefficient), "previous_coefficient": str(old),
        "gain": str(coefficient-old), "gain_decimal": float(coefficient-old),
        "platform": platform.platform(),
        "compiler": subprocess.check_output([compiler, "--version"], text=True),
        "flags": ["-O2", "-std=c++17", "-frounding-math", "-fno-fast-math", "-ffp-contract=off"],
        "source_hashes": {name: digest(OWNER / "code" / name)
                          for name in ["audit_verify.cpp", "verify2.cpp", "audit_to_txt.py"]},
        "status": "exact arithmetic passed; interval runs pending",
    }
    summary = HERE / "verification.json"
    summary.write_text(json.dumps(record, indent=2) + "\n")
    with tempfile.TemporaryDirectory(prefix="polya-doppler-sharper-") as build:
        build = Path(build)
        audit_input = build / "audit_input.txt"
        subprocess.run(["python3", str(OWNER/"code/audit_to_txt.py"), str(certificate), str(audit_input)], check=True)
        jobs = []
        for name, input_path, tail in [
            ("audit_verify", audit_input, ["51", "262144", "55", "32"]),
            ("verify2", OWNER/"certificate/doppler_certificate.txt", ["51", "262144", "110", "64"]),
        ]:
            exe = build/name
            subprocess.run([compiler, *record["flags"], str(OWNER/"code"/(name+".cpp")), "-o", str(exe)], check=True)
            jobs.append((name, exe, input_path, tail))

        def run(job):
            name, exe, input_path, tail = job
            started = time.monotonic()
            result = subprocess.run([str(exe), str(input_path), *tail], text=True, stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
            elapsed = time.monotonic()-started
            receipt = HERE/(name+"_receipt.txt")
            receipt.write_text(f"Source: {OWNER/'code'/(name+'.cpp')}\n"
                               f"Source SHA256: {record['source_hashes'][name+'.cpp']}\n"
                               f"Arguments: {' '.join(tail)}\n"
                               f"Compiler flags: {' '.join(record['flags'])}\n"
                               f"Input SHA256: {digest(input_path)}\n"
                               + result.stdout + f"\nExit code: {result.returncode}\nElapsed seconds: {elapsed:.3f}\n")
            success = result.returncode == 0 and "VERIFIED" in result.stdout
            print(name, "PASS" if success else "FAIL", f"{elapsed:.3f}s", flush=True)
            return {"name": name, "success": success, "elapsed_seconds": elapsed,
                    "receipt_sha256": digest(receipt)}

        with concurrent.futures.ThreadPoolExecutor(max_workers=2) as executor:
            record["runs"] = list(executor.map(run, jobs))
    record["status"] = "both complete interval covers passed" if all(r["success"] for r in record["runs"]) else "verification failed"
    summary.write_text(json.dumps(record, indent=2) + "\n")
    print(record["status"], flush=True)
    assert all(r["success"] for r in record["runs"])


if __name__ == "__main__":
    main()
