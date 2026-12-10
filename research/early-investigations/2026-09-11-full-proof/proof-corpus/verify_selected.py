#!/usr/bin/env python3
"""Rerun selected existing exact certificates; preserve outputs only here.

These checks are not Lean proofs and do not prove Pólya.  Existing source
files are read-only.  The C++ executable lives in temporary storage.
"""
from pathlib import Path
import json
import os
import platform
import subprocess
import sys
import tempfile
import time

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[3]
CERT = ROOT / "research/all-domains/2026-09-11-proof-synthesis/certificates"


def main():
    records = []
    env = dict(os.environ, OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1")

    def run(name, command):
        started = time.monotonic()
        result = subprocess.run(command, cwd=ROOT, env=env, text=True,
                                stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
        (HERE / (name + ".txt")).write_text(result.stdout)
        record = {"name": name, "command": command, "exit_code": result.returncode,
                  "seconds": round(time.monotonic() - started, 3)}
        records.append(record)
        print(json.dumps(record), flush=True)
        return result.returncode

    run("data_consistency", [sys.executable, "-B", str(CERT / "check_multishift_data.py")])
    run("joint_frame", [sys.executable, "-B", str(CERT / "polya_joint_frame_verifier.py"), "--darboux"])
    run("shifted_cap", [sys.executable, "-B", str(ROOT / "research/all-domains/2026-09-10-shifted-cap-obstruction/computations/check_exact.py")])
    with tempfile.TemporaryDirectory(prefix="polya-multishift-audit-") as scratch:
        binary = str(Path(scratch) / "multishift")
        status = run("multishift_compile", ["c++", "-O2", "-std=c++17", "-fsanitize=undefined",
                     "-fno-sanitize-recover=undefined", str(CERT / "polya_multishift_certificate.cpp"), "-o", binary])
        if status == 0:
            run("multishift_product", [binary])
            run("multishift_endpoint", [binary, "--endpoint"])
    (HERE / "verification.json").write_text(json.dumps(
        {"python": sys.version, "platform": platform.platform(), "runs": records,
         "scope": "Exact arithmetic executions, not a Lean or analytic proof of full Polya."},
        indent=2) + "\n")
    return 0 if all(r["exit_code"] == 0 for r in records) else 1


if __name__ == "__main__":
    raise SystemExit(main())
