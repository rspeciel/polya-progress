#!/usr/bin/env python3
"""Fresh disk and compact-region regeneration; original inputs remain read-only.

Run with an unoptimized Python containing numpy/scipy/gmpy2. Execution location
(__file__) is redirected; the low-cover phase-unwrapping comparison is strengthened
to exact rational arithmetic. Original Python/C bytes are hashed and preserved.
Native products live in a temporary directory and are removed on completion.
"""
from __future__ import annotations
import argparse
import concurrent.futures
import ctypes
import hashlib
import importlib.util
import json
import os
from pathlib import Path
import platform
import shutil
import subprocess
import sys
import tempfile
import time
import types

PROJECT = Path(__file__).resolve().parents[4]
SOURCE = PROJECT / "research/eccentric-annuli/2026-10-18-eccentric-proof-simplification/verification"
OUTPUT = Path(os.environ.get("POLYA_ECCENTRIC_OUTPUT",
              str(Path(__file__).resolve().parents[1] / "disk-compact"))).resolve()
SELF = Path(__file__).resolve()
ENV = dict(os.environ, PYTHONDONTWRITEBYTECODE="1", PYTHONUNBUFFERED="1")
ENV.pop("PYTHONOPTIMIZE", None)


def digest(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()


def save(name, value):
    (OUTPUT / name).write_text(json.dumps(value, indent=2) + "\n")


def module():
    spec = importlib.util.spec_from_file_location("bundle_reproduce", SOURCE / "reproduce.py")
    obj = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(obj)
    return obj


def job(label, command):
    start = time.monotonic()
    receipt = {"command": [str(x) for x in command], "started_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime())}
    print("START", label, flush=True)
    with (OUTPUT / (label + ".log")).open("w") as log:
        run = subprocess.run(command, cwd=OUTPUT, env=ENV, stdout=log, stderr=subprocess.STDOUT)
    receipt.update(returncode=run.returncode, seconds=time.monotonic()-start,
                   log_sha256=digest(OUTPUT / (label + ".log")))
    save(label + ".json", receipt)
    print("END", label, "status", run.returncode, "seconds", round(receipt["seconds"], 2), flush=True)
    if run.returncode:
        raise RuntimeError(label + " failed; see its log")
    return receipt


def command(script, *args):
    return [sys.executable, "-B", str(SELF), "--execute", script, *map(str, args)]


def exact_low_module():
    """Make the strict unwrapping upper-endpoint comparison exactly rational."""
    original = (SOURCE / "certification_interval.py").read_text()
    old = "b.hi<nextb.lo+1"
    new = "Fraction(b.hi)<Fraction(nextb.lo)+1"
    assert original.count(old) == 1
    strengthened = original.replace(old, new)
    obj = types.ModuleType("certification_interval")
    obj.__file__ = str(SOURCE / "certification_interval.py")
    exec(compile(strengthened, obj.__file__, "exec"), obj.__dict__)
    sys.modules["certification_interval"] = obj
    save("exact_low_guard.json", {"original_sha256": hashlib.sha256(original.encode()).hexdigest(),
         "strengthened_sha256": hashlib.sha256(strengthened.encode()).hexdigest(),
         "replacement": [old, new], "replacement_count": 1,
         "reason": "Avoid a rounded Decimal upper endpoint in a strict phase-unwrapping comparison."})
    return obj


def compile_native(native, mpfr):
    flags = ["-std=c11", "-O2", "-frounding-math", "-fno-fast-math", "-ffp-contract=off"]
    for stem in ("certification_disk", "certification_disk_poly", "weighted_phase_quantize"):
        target = native / (stem + ".so")
        build = ["clang", *flags, "-dynamiclib", "-Wl,-headerpad_max_install_names",
                 str(SOURCE / (stem + ".c")), str(mpfr), "-o", str(target)]
        job("build_" + stem, build)
        linked = subprocess.check_output(["otool", "-L", str(target)], text=True)
        old = [line.strip().split(" (")[0] for line in linked.splitlines()[1:]
               if "libmpfr" in line][0]
        if old != str(mpfr):
            subprocess.run(["install_name_tool", "-change", old, str(mpfr), str(target)], check=True)
            subprocess.run(["codesign", "--force", "--sign", "-", str(target)], check=True,
                           stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
        ctypes.CDLL(str(target))
        (OUTPUT / target.name).symlink_to(target)


def main():
    if not __debug__:
        raise RuntimeError("Assertions must remain enabled")
    OUTPUT.mkdir(parents=True, exist_ok=True)
    if (OUTPUT / "completion.json").exists():
        raise RuntimeError("Existing completion record: refusing to overwrite")
    import numpy as np
    import scipy
    import gmpy2
    mpfr = Path(gmpy2.__file__).parent.parent / "gmpy2.libs/libmpfr.6.dylib"
    assert mpfr.is_file() and ctypes.sizeof(ctypes.c_long) == 8 and sys.float_info.mant_dig == 53
    lib = ctypes.CDLL(str(mpfr))
    lib.mpfr_get_version.restype = ctypes.c_char_p
    for symbol in ("mpfr_jn", "mpfr_yn", "mpfr_j0", "mpfr_j1", "mpfr_y0", "mpfr_y1"):
        getattr(lib, symbol)
    source_hashes = {p.name: digest(p) for p in SOURCE.iterdir() if p.suffix in (".py", ".c")}
    save("environment.json", {"python": sys.version, "platform": platform.platform(),
         "numpy": np.__version__, "scipy": scipy.__version__, "gmpy2": gmpy2.version(),
         "mpfr": lib.mpfr_get_version().decode(), "mpfr_path": str(mpfr), "mpfr_sha256": digest(mpfr),
         "compiler": subprocess.check_output(["clang", "--version"], text=True),
         "c_long_bytes": ctypes.sizeof(ctypes.c_long), "source_sha256": source_hashes})
    reproduced = module()
    reproduced.verify_manifest(SOURCE)
    start = time.monotonic()
    with tempfile.TemporaryDirectory(prefix="eccentric-native-") as tmp:
        native = Path(tmp)
        try:
            compile_native(native, mpfr)
            # Mathematical outputs have separate filenames; no accepted source/data is overwritten.
            with concurrent.futures.ThreadPoolExecutor(max_workers=3) as pool:
                work = [pool.submit(job, "disk_envelope_" + str(i), command(*args))
                        for i, args in enumerate(reproduced.DISK_COMMANDS, 1)]
                work.append(pool.submit(job, "disk_prefix", command("root_disk_width_certificate.py")))
                for future in concurrent.futures.as_completed(work):
                    future.result()
            report = reproduced.regenerated_disks(OUTPUT)
            save("regenerated_disk_audit.json", report)
            job("rectangle_generation", command("certification_rectangles.py", "3/5", "20", "200"))
            job("rectangle_recompute", command("certification_rectangles_audit.py", reproduced.TAG, "recompute"))
            # Regenerate the low cover, then re-evaluate every freshly accepted anchor.
            job("low_cover_generation", command("certification_cover.py", "20"))
            # The imported checker is the original source, with data path explicitly selected.
            (OUTPUT / "certification_interval.py").symlink_to(SOURCE / "certification_interval.py")
            low_report = reproduced.low_cover(OUTPUT, original=False, numerical=True)
            save("low_cover_recomputed.json", low_report)
        finally:
            for stem in ("certification_disk", "certification_disk_poly", "weighted_phase_quantize"):
                path = OUTPUT / (stem + ".so")
                if path.is_symlink():
                    path.unlink()
            path = OUTPUT / "certification_interval.py"
            if path.is_symlink():
                path.unlink()
    reproduced.verify_manifest(SOURCE)
    assert source_hashes == {p.name: digest(p) for p in SOURCE.iterdir() if p.suffix in (".py", ".c")}
    save("completion.json", {"status": "pass", "seconds": time.monotonic()-start,
         "original_sources_unchanged": True, "files": {p.name: digest(p) for p in OUTPUT.iterdir() if p.is_file()}})
    print("PASS disk and compact-region regeneration", flush=True)


if __name__ == "__main__":
    if len(sys.argv) >= 3 and sys.argv[1] == "--execute":
        name = sys.argv[2]
        assert Path(name).name == name and name.endswith(".py")
        source = SOURCE / name
        sys.path.insert(0, str(SOURCE))
        sys.argv = [str(source), *sys.argv[3:]]
        if name == "certification_cover.py":
            exact_low_module()
        # The original generator text is executed without editing or copying its file.
        exec(compile(source.read_bytes(), str(source), "exec"),
             {"__name__": "__main__", "__file__": str(OUTPUT / name)})
    else:
        main()
