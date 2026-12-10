#!/usr/bin/env python3
"""Tighten the existing witness's threshold; retain exact execution receipts.

The canonical C++ checker is read, never edited. Only its acceptance threshold,
work guard, and reporting text change in a temporary compiled derivative.
The enclosure algorithm and exact spline data remain identical. A second,
arbitrary-precision implementation is supplied separately by the auditor.
"""
import argparse
from fractions import Fraction
import hashlib
import json
from pathlib import Path
import subprocess
import tempfile
import time

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
SOURCE = ROOT / "research/all-domains/2026-09-11-proof-synthesis/certificates/polya_multishift_certificate.cpp"
DATA = ROOT / "research/all-domains/2026-09-11-proof-synthesis/data/polya_multishift_data.json"


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--epsilon", default="1/1000", type=Fraction)
    p.add_argument("--mode", choices=("product", "endpoint"), default="product")
    p.add_argument("--sanitize", action="store_true")
    p.add_argument("--max-boxes", type=int, default=30_000_000)
    p.add_argument("--timeout", type=int, default=600)
    p.add_argument("--output", required=True, type=Path)
    args = p.parse_args()
    epsilon = args.epsilon
    assert 0 < epsilon < Fraction(1, 500)
    assert max(epsilon.numerator, epsilon.denominator) <= 10**9
    assert 0 < args.max_boxes <= 100_000_000
    rho = 1 - epsilon
    data_bytes = DATA.read_bytes()
    assert hashlib.sha256(data_bytes).hexdigest() == "2da25c118cb750b9f1d13983af740526e1ad69ec0bb9ab935a2e0feba6201269"
    d = json.loads(data_bytes)
    weighted = sum((3*i+1)*row[i]+(3*i+2)*row[i+1]
                   for row in d["values"] for i in range(120))
    raw_cost = Fraction(weighted, 3*d["n"]**2*d["data_denominator"])
    assert raw_cost == Fraction(855341549323, 644245094400)
    coefficient = 4*rho/raw_cost
    original = SOURCE.read_text()
    assert hashlib.sha256(original.encode()).hexdigest() == "31590f436ed30b49cc2c1c5923a000351829cea9486848ce12b9de536b30a59f"
    source = original
    replacements = [
        ("if((I)500*bound+SCALE>=0)",
         f"if((I){epsilon.denominator}*bound+(I){epsilon.numerator}*SCALE>=0)"),
        ("if(inspected>100000000ULL)", f"if(inspected>{args.max_boxes}ULL)"),
        ('std::cout<<"rho=499/500; C=4276707746615/3214783021056 < 4/3\\n";',
         f'std::cout<<"rho={rho}; C0={raw_cost}; C={raw_cost/rho}; coefficient/pi={coefficient}\\n";'),
    ]
    for old, new in replacements:
        assert source.count(old) == 1, old
        source = source.replace(old, new)
    flags = ["-O2", "-std=c++17"]
    if args.sanitize:
        flags += ["-g", "-fsanitize=undefined,integer", "-fno-sanitize-recover=all"]
    start = time.monotonic()
    with tempfile.TemporaryDirectory(prefix="polya-coefficient-") as td:
        cpp, exe = Path(td)/"certificate.cpp", Path(td)/"certificate"
        cpp.write_text(source)
        compiler = subprocess.check_output(["c++", "--version"], text=True).strip()
        build = subprocess.run(["c++", *flags, str(cpp), "-o", str(exe)],
                               text=True, capture_output=True, timeout=120)
        stdout = stderr = ""
        returncode = build.returncode
        timed_out = False
        if returncode == 0:
            command = [str(exe)] + (["--endpoint"] if args.mode == "endpoint" else [])
            try:
                run = subprocess.run(command, text=True, capture_output=True, timeout=args.timeout)
                returncode, stdout, stderr = run.returncode, run.stdout, run.stderr
            except subprocess.TimeoutExpired as error:
                timed_out = True
                returncode = 124
                stdout = error.stdout or b""
                stderr = error.stderr or b""
                if isinstance(stdout, bytes): stdout = stdout.decode()
                if isinstance(stderr, bytes): stderr = stderr.decode()
    passed = returncode == 0 and "EXACT CERTIFICATE PASSED" in stdout
    receipt = {
        "status": "PASS" if passed else "INCOMPLETE_OR_FAILED",
        "rho": str(rho), "epsilon": str(epsilon),
        "raw_cost": str(raw_cost), "effective_cost": str(raw_cost/rho),
        "coefficient_over_pi": str(coefficient),
        "coefficient_decimal_diagnostic": float(coefficient),
        "mode": args.mode, "sanitizers": args.sanitize,
        "compiler": compiler, "flags": flags,
        "source_sha256": hashlib.sha256(original.encode()).hexdigest(),
        "derived_source_sha256": hashlib.sha256(source.encode()).hexdigest(),
        "data_sha256": hashlib.sha256(data_bytes).hexdigest(),
        "driver_sha256": hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
        "replacements": replacements,
        "returncode": returncode, "timed_out": timed_out,
        "max_boxes": args.max_boxes, "timeout_seconds": args.timeout,
        "elapsed_seconds": time.monotonic()-start,
        "compile_stdout": build.stdout, "compile_stderr": build.stderr,
        "stdout": stdout, "stderr": stderr,
        "scope": "All q,s>0 in [0,2]x[0,1]; analytic q>=2 tail unchanged. No finite spectral sampling or Lean proof.",
    }
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(receipt, indent=2)+"\n")
    print(json.dumps({k: receipt[k] for k in ["status", "rho", "coefficient_over_pi", "coefficient_decimal_diagnostic", "elapsed_seconds", "returncode"]}, indent=2))
    print(stdout, end="")
    if not passed: print(stderr)
    raise SystemExit(0 if passed else 1)


if __name__ == "__main__":
    main()
