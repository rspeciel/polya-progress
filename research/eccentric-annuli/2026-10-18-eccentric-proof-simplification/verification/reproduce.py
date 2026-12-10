#!/usr/bin/env python3
"""Build, audit, or regenerate the eccentric-annulus proof certificates.

Default: --audit.  --full first audits the accepted data, then works only
in a new reproduction_* child directory.  Run without Python -O/-OO.
"""

from __future__ import annotations

import argparse
import csv
import ctypes
import ctypes.util
from fractions import Fraction as F
import gzip
import hashlib
import importlib.util
import json
import math
import os
from pathlib import Path
import shlex
import shutil
import subprocess
import sys
import tempfile
import time


ROOT = Path(__file__).resolve().parent
PYTHON = sys.executable
TAG = "20_200_slope_3-5"
LOW_SHA = "f94377bfefc6b392399017d3a26da2aec5f7c4fd435ac21da1d78e09a7065fa8"
ANALYTIC = (
    "verify_analytic_constants.py",
    "weighted_p4_factorization.py",
    "weighted_evanescent_constants.py",
    "weighted_macro_budget_check.py",
    "weighted_bprime_certificate.py",
)
ENVELOPES = (
    ("certification_disk_envelope_3_500_none_4-25_1.csv.gz",
     3, 500, None, F(4, 25), F(1)),
    ("certification_disk_envelope_330_500_none_1-25_4.csv.gz",
     330, 500, None, F(1, 25), F(4)),
    ("certification_disk_envelope_500_1000_3-50_1-25_4.csv.gz",
     500, 1000, F(3, 50), F(1, 25), F(4)),
    ("certification_disk_band_1000_5000_eps_1_20.csv.gz",
     1000, 5000, F(1, 20), F(1, 20), F(0)),
    ("certification_disk_envelope_5000_65536_4-25_4-25_1.csv.gz",
     5000, 65536, F(4, 25), F(4, 25), F(1)),
)
DISK_COMMANDS = (
    ("certification_disk_envelope.py", "3", "500", "none", "4/25", "1", "1/8", "fast"),
    ("certification_disk_envelope.py", "330", "500", "none", "1/25", "4", "1/8", "fast"),
    ("certification_disk_envelope.py", "500", "1000", "3/50", "1/25", "4", "1/8", "fast"),
    ("certification_disk_band.py", "1000", "5000", "1", "20"),
    ("certification_disk_envelope.py", "5000", "65536", "4/25", "4/25", "1", "1/4", "coarse"),
)


def require_files(base: Path, names) -> None:
    missing = [str(name) for name in names if not (base / name).is_file()]
    if missing:
        raise FileNotFoundError("Incomplete bundle; missing: " + ", ".join(missing))


def digest(path: Path) -> str:
    value = hashlib.sha256()
    with path.open("rb") as source:
        for block in iter(lambda: source.read(1024*1024), b""):
            value.update(block)
    return value.hexdigest()


def verify_manifest(base: Path) -> None:
    """Check listed files and require complete Python/C source coverage."""
    manifest = base / "MANIFEST.sha256"
    if not manifest.is_file():
        raise FileNotFoundError("MANIFEST.sha256 is required; use the complete verification bundle.")
    listed = set()
    for line in manifest.read_text().splitlines():
        if not line.strip() or line.lstrip().startswith("#"):
            continue
        checksum, name = line.split(maxsplit=1)
        if name.startswith("*"):
            name = name[1:]
        relative = Path(name)
        assert len(checksum) == 64 and int(checksum, 16) >= 0
        assert not relative.is_absolute() and ".." not in relative.parts
        normalized = relative.as_posix()
        assert normalized not in listed
        assert relative.name != "MANIFEST.sha256"
        assert relative.suffix != ".so" and relative.name != "root_bprime_stable"
        path = base / relative
        assert path.resolve().is_relative_to(base.resolve()) and path.is_file()
        assert digest(path) == checksum.lower(), ("SHA256 mismatch", normalized)
        listed.add(normalized)
    sources = set()
    for path in base.rglob("*"):
        relative = path.relative_to(base)
        if any(part.startswith("reproduction_") for part in relative.parts[:-1]):
            continue
        if path.is_file() and path.suffix in (".py", ".c"):
            sources.add(relative.as_posix())
    assert sources and sources <= listed, ("Unmanifested source files", sorted(sources-listed))
    print("PASS MANIFEST.sha256:", len(listed), "files; all", len(sources),
          "Python/C source files covered.", flush=True)


def run(command, base: Path, log: Path | None = None) -> None:
    command = [str(x) for x in command]
    print("\n$ " + shlex.join(command), flush=True)
    env = os.environ.copy()
    env.pop("PYTHONOPTIMIZE", None)
    env["PYTHONDONTWRITEBYTECODE"] = "1"
    env["PYTHONUNBUFFERED"] = "1"
    if log is None:
        subprocess.run(command, cwd=base, env=env, check=True)
        return
    log.parent.mkdir(parents=True, exist_ok=True)
    print("Log:", log, flush=True)
    with log.open("w") as out:
        process = subprocess.Popen(command, cwd=base, env=env, text=True,
                                   stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
        assert process.stdout is not None
        for line in process.stdout:
            print(line, end="", flush=True)
            out.write(line)
            out.flush()
        status = process.wait()
    if status:
        raise subprocess.CalledProcessError(status, command)


def runtime(*, compiler=False, scipy=False) -> str | None:
    if ctypes.sizeof(ctypes.c_long) != 8 or sys.float_info.mant_dig != 53:
        raise RuntimeError("This implementation requires LP64 and IEEE binary64.")
    if compiler:
        if not sys.platform.startswith("linux"):
            raise RuntimeError("The supplied shared-library build targets Linux.")
        if shutil.which("gcc") is None:
            raise RuntimeError("gcc is required for --build and --full.")
        soname = ctypes.util.find_library("mpfr")
        if soname is None:
            raise RuntimeError("The MPFR 4.x shared library was not found.")
        lib = ctypes.CDLL(soname)
        lib.mpfr_get_version.restype = ctypes.c_char_p
        version = lib.mpfr_get_version().decode("ascii")
        if version.split(".", 1)[0] != "4":
            raise RuntimeError("The supported MPFR major version is 4; found " + version)
        for symbol in ("mpfr_jn", "mpfr_yn", "mpfr_j0", "mpfr_j1", "mpfr_y0", "mpfr_y1"):
            getattr(lib, symbol)
        print("MPFR", version, "via", soname, flush=True)
    else:
        soname = None
    if not compiler or scipy:
        import numpy as np
        print("Python", sys.version.split()[0], "NumPy", np.__version__, flush=True)
    if scipy:
        import scipy as sp
        print("SciPy", sp.__version__, "(partition proposal only)", flush=True)
    return soname


def build_commands(soname: str):
    link = soname if os.path.isabs(soname) else "-Wl,-l:" + soname
    strict = ["-frounding-math", "-fno-fast-math", "-ffp-contract=off"]
    return [
        ["gcc", "-std=c11", "-O2", *strict, "-shared", "-fPIC",
         "certification_disk.c", link, "-lm", "-o", "certification_disk.so"],
        ["gcc", "-std=c11", "-O2", *strict, "-shared", "-fPIC",
         "certification_disk_poly.c", link, "-lm", "-o", "certification_disk_poly.so"],
        ["gcc", "-std=c11", "-O2", "-shared", "-fPIC",
         "weighted_phase_quantize.c", link, "-lm", "-o", "weighted_phase_quantize.so"],
        ["gcc", "-std=c11", "-O2", "root_bprime_stable.c", link, "-lm",
         "-o", "root_bprime_stable"],
    ]


def build(base: Path, logdir: Path | None = None) -> None:
    require_files(base, ("certification_disk.c", "certification_disk_poly.c",
                        "weighted_phase_quantize.c", "root_bprime_stable.c",
                        "root_bprime_verify.c"))
    soname = runtime(compiler=True)
    assert soname is not None
    for index, command in enumerate(build_commands(soname), 1):
        run(command, base, None if logdir is None else logdir / f"build_{index}.txt")
    print("PASS all four native build targets.", flush=True)


def low_cover(base: Path, *, original: bool, numerical: bool = False):
    """Check exact radius coverage; optionally recompute every spectral anchor."""
    path = base / "certification_cover_20.jsonl"
    if original:
        assert hashlib.sha256(path.read_bytes()).hexdigest() == LOW_SHA
    module = None
    if numerical:
        spec = importlib.util.spec_from_file_location(
            "_regenerated_interval", base / "certification_interval.py")
        assert spec is not None and spec.loader is not None
        module = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(module)
    last = {}
    counts = [0, 0]
    minimum = None
    with path.open() as source:
        for line in source:
            z = json.loads(line)
            j = z["j"]
            u, v, k, mu = (F(z[h]) for h in ("u", "v", "k", "mu"))
            assert 3 <= j < 100 and u == last.get(j, 0) and 0 <= u < v < 1
            assert k*k*(1-v*v) >= 4*j and 0 <= mu <= u*k
            last[j] = v
            if z["method"] == "disk":
                assert int(z["count_difference"]) < j
                if module is not None:
                    assert module.data(z["k"])["D"] - module.data(z["mu"])["D"] < j
                counts[0] += 1
            else:
                assert z["method"] == "phase" and F(z["margin_lower"]) > 0
                margin = F(z["margin_lower"])
                if module is not None:
                    margin = F(module.screen(z["k"], z["mu"], j)["margin"].lo)
                    assert margin > 0
                minimum = margin if minimum is None else min(minimum, margin)
                counts[1] += 1
            if numerical and sum(counts) % 100 == 0:
                print("Low-radius anchors recomputed:", sum(counts), flush=True)
    assert set(last) == set(range(3, 100))
    for j, v in last.items():
        assert v*v >= 1-F(j, 100) or v >= F(8*j, 8*j+9)
    if original:
        assert counts == [716, 322]
    answer = {"disk_cells": counts[0], "phase_cells": counts[1],
              "minimum_phase_margin": str(minimum), "spectral_recomputation": numerical}
    print("PASS low-radius coverage:", json.dumps(answer), flush=True)
    return answer


def analytic(base: Path, logdir: Path | None = None) -> None:
    require_files(base, ANALYTIC)
    for script in ANALYTIC:
        run([PYTHON, script], base,
            None if logdir is None else logdir / (Path(script).stem + ".txt"))


def audit(base: Path) -> None:
    verify_manifest(base)
    runtime()
    require_files(base, [*ANALYTIC, "certification_cover_20.jsonl",
                        "certification_disk_audit.py", "root_disk_width_nodes.csv.gz",
                        "weighted_reflection_merge_audit.py",
                        "weighted_reflection_cells_complete.csv",
                        "certification_rectangles_audit.py",
                        f"certification_rectangles_{TAG}.csv.gz",
                        f"certification_rectangles_{TAG}_summary.json",
                        f"certification_circles_{TAG}.npz",
                        *(row[0] for row in ENVELOPES)])
    analytic(base)
    low_cover(base, original=True)
    run([PYTHON, "certification_disk_audit.py"], base)
    run([PYTHON, "weighted_reflection_merge_audit.py", "--final-only"], base)
    run([PYTHON, "certification_rectangles_audit.py", TAG], base)
    print("\nPASS accepted-data audits. See README.txt for the computations they do not replay.",
          flush=True)


def regenerated_disks(base: Path):
    """Repeat mathematical comparisons without original hashes or cell counts."""
    scale = 2**20
    report = {}
    for filename, start, stop, upper, lower, constant in ENVELOPES:
        coefficients = [x for x in (upper, lower, constant) if x is not None]
        q = math.lcm(2, *(x.denominator for x in coefficients))
        denominator = 4*q*scale*scale
        ul = None if upper is None else int(q*(F(1, 2)-upper))
        ll = int(q*(F(1, 2)+lower))
        lc = int(q*constant)
        assert start >= 2*(F(1, 2)+lower)
        assert upper is None or start >= 2*(F(1, 2)-upper)
        previous = start*scale
        count = 0
        with gzip.open(base / filename, "rt") as source:
            reader = csv.DictReader(source)
            assert reader.fieldnames == ["left_units", "right_units", "D_lower_left", "D_upper_right"]
            for row in reader:
                a, b, dl, du = (int(row[h]) for h in reader.fieldnames)
                assert a == previous and a < b <= stop*scale and 0 <= dl <= du
                assert denominator*dl >= q*b*b-4*ll*b*scale-4*lc*scale*scale
                if ul is not None:
                    assert q*a*a-4*ul*a*scale >= denominator*du
                previous = b
                count += 1
        assert previous == stop*scale and count > 0
        report[filename] = count
        print("PASS regenerated disk envelope:", filename, "cells", count, flush=True)

    nodes = []
    prefix = [0]
    s = 128
    denominator = 4*s*s
    with gzip.open(base / "root_disk_width_nodes.csv.gz", "rt") as source:
        reader = csv.DictReader(source)
        assert reader.fieldnames == ["frequency_units", "D_lower", "D_upper"]
        for row in reader:
            n, lo, hi = (int(row[h]) for h in reader.fieldnames)
            assert n == len(nodes) and 0 <= lo <= hi
            nodes.append((lo, hi))
            if n:
                prefix.append(max(prefix[-1], n*n-denominator*nodes[n-1][0]))
    assert len(nodes) == 64001 and nodes[0] == (0, 0)
    outer_lower = min(n*n-denominator*nodes[n+1][1] for n in range(20*s, 200*s))
    gap = outer_lower-prefix[10*s]
    assert gap > 0
    pi_upper = F(3141592653589794, 10**15)
    least = None
    for n in range(200*s, 500*s):
        b = F(n+1, s)
        mu = (1-F(3, 4)/pi_upper)*b+F(25, 9)/pi_upper
        u = mu*s
        index = -(-u.numerator//u.denominator)
        assert 0 <= index < len(prefix)
        residual = n*n-denominator*nodes[n+1][1]-prefix[index]
        assert residual > 0
        least = residual if least is None else min(least, residual)
    report["small_mu_gap"] = str(F(gap, denominator))
    report["middle_frequency_gap"] = str(F(least, denominator))
    print("PASS regenerated disk-prefix exclusions:", report["small_mu_gap"],
          report["middle_frequency_gap"], flush=True)
    return report


def full() -> None:
    # These original hash/coverage checks must precede any regeneration.
    audit(ROOT)
    runtime(compiler=True, scipy=True)
    require_files(ROOT, ("certification_cover.py", "certification_interval.py",
                         "certification_diag.py", "root_bprime_stable.c",
                         "root_bprime_verify.c", "certification_disk.c",
                         "certification_disk_poly.c", "weighted_phase_quantize.c",
                         "certification_disk_envelope.py", "certification_disk_band.py",
                         "root_disk_width_certificate.py", "certification_rectangles.py",
                         "weighted_reflection_certificate.py"))
    work = Path(tempfile.mkdtemp(prefix="reproduction_", dir=ROOT))
    print("\nRegeneration directory:", work, flush=True)
    print("Accepted source data will remain unchanged.", flush=True)
    for path in ROOT.iterdir():
        if path.is_file() and path.name.endswith((".py", ".c", ".csv", ".csv.gz",
                                                 ".jsonl", ".npz", ".json")):
            shutil.copy2(path, work / path.name)
    logs = work / "logs"
    logs.mkdir()
    try:
        build(work, logs)
        analytic(work, logs)
        run([PYTHON, "certification_cover.py", "20"], work, logs / "low_radius_generation.txt")
        low_report = low_cover(work, original=False, numerical=True)
        (logs / "low_radius_recomputed.json").write_text(json.dumps(low_report, indent=2)+"\n")
        run([work / "root_bprime_stable", "13824", "8"], work,
            logs / "bprime_finite.txt")
        for index, command in enumerate(DISK_COMMANDS, 1):
            run([PYTHON, *command], work, logs / f"disk_generation_{index}.txt")
        run([PYTHON, "root_disk_width_certificate.py"], work, logs / "disk_prefix_generation.txt")
        disk_report = regenerated_disks(work)
        (logs / "disk_regenerated_audit.json").write_text(json.dumps(disk_report, indent=2)+"\n")
        run([PYTHON, "certification_rectangles.py", "3/5", "20", "200"], work,
            logs / "rectangle_generation.txt")
        run([PYTHON, "certification_rectangles_audit.py", TAG, "recompute"], work,
            logs / "rectangle_recomputed_audit.txt")
        run([PYTHON, "weighted_reflection_certificate.py", "--start", "20", "--stop", "500",
             "--csv", "weighted_reflection_cells_complete.csv"], work,
            logs / "reflection_generation.txt")
        run([PYTHON, "weighted_reflection_merge_audit.py", "--final-only"], work,
            logs / "reflection_final_audit.txt")
    except BaseException:
        print("\nRegeneration stopped. Partial files and logs remain in", work,
              "\nThe accepted bundle data have not been overwritten.", flush=True)
        raise
    print("\nPASS complete regeneration and mathematical audits.", flush=True)
    print("Regenerated certificates and logs:", work, flush=True)
    print("Regenerated gzip hashes and partition sizes need not match the accepted files.", flush=True)


def dry_run(mode: str) -> None:
    print("DRY RUN: no files will be changed and no subprocesses will run.")
    print("First verify MANIFEST.sha256, including complete Python/C source coverage.")
    if mode != "build":
        for script in ANALYTIC:
            print(shlex.join([PYTHON, script]))
        print("Check the stored low-radius hash, exact coverage, anchors, and recorded tests.")
        for command in ([PYTHON, "certification_disk_audit.py"],
                        [PYTHON, "weighted_reflection_merge_audit.py", "--final-only"],
                        [PYTHON, "certification_rectangles_audit.py", TAG]):
            print(shlex.join(command))
    if mode in ("build", "full"):
        if mode == "full":
            print("Create a unique reproduction_* child directory; copy required sources/data.")
        for command in build_commands("libmpfr.so.6"):
            print(shlex.join(command))
    if mode == "full":
        for script in ANALYTIC:
            print(shlex.join([PYTHON, script]))
        print(shlex.join([PYTHON, "certification_cover.py", "20"]))
        print("Recompute every regenerated low-radius anchor with certification_interval.py.")
        print("./root_bprime_stable 13824 8")
        for command in DISK_COMMANDS:
            print(shlex.join([PYTHON, *command]))
        print(shlex.join([PYTHON, "root_disk_width_certificate.py"]))
        print("Check regenerated disk envelopes and prefix gaps without original hash equality.")
        for command in ([PYTHON, "certification_rectangles.py", "3/5", "20", "200"],
                        [PYTHON, "certification_rectangles_audit.py", TAG, "recompute"],
                        [PYTHON, "weighted_reflection_certificate.py", "--start", "20",
                         "--stop", "500", "--csv", "weighted_reflection_cells_complete.csv"],
                        [PYTHON, "weighted_reflection_merge_audit.py", "--final-only"]):
            print(shlex.join(command))


def main() -> None:
    if not __debug__:
        raise RuntimeError("Assertions are part of the certificates; do not run Python with -O or -OO.")
    parser = argparse.ArgumentParser(description=__doc__)
    modes = parser.add_mutually_exclusive_group()
    modes.add_argument("--build", action="store_true", help="Compile the four native targets in this directory.")
    modes.add_argument("--audit", action="store_true", help="Audit the accepted data and analytic constants (default).")
    modes.add_argument("--full", action="store_true", help="Audit accepted files, then regenerate in a new child directory.")
    parser.add_argument("--dry-run", action="store_true", help="Print the selected workflow without checking files or running it.")
    args = parser.parse_args()
    begin = time.monotonic()
    if args.dry_run:
        dry_run("build" if args.build else "full" if args.full else "audit")
        return
    if args.build:
        verify_manifest(ROOT)
        build(ROOT)
    elif args.full:
        full()
    else:
        audit(ROOT)
    print(f"Finished in {time.monotonic()-begin:.1f} seconds.", flush=True)


if __name__ == "__main__":
    main()
