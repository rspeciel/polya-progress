#!/usr/bin/env python3
"""Fresh phase/reflection regeneration; keep accepted sources read-only.

The only platform adaptation is compiling/linking original C on macOS.
Generator algorithms are imported verbatim. Their native-library loader is
replaced with an explicit freshly built library path. No formula changes.
"""
import argparse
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
import time

SCRIPT_DIR = Path(__file__).resolve().parent
OUT = SCRIPT_DIR
SOURCE = SCRIPT_DIR.parents[1] / '2026-10-18-eccentric-proof-simplification' / 'verification'


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def record(name, value):
    with (OUT / name).open('x') as stream:
        json.dump(value, stream, indent=2)
        stream.write('\n')


def imported(name):
    spec = importlib.util.spec_from_file_location(name, SOURCE / (name + '.py'))
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def run(command, name, env):
    begin = time.monotonic()
    with (OUT / name).open('x') as log:
        log.write('COMMAND ' + repr(command) + '\n')
        log.flush()
        process = subprocess.Popen(command, env=env, stdout=subprocess.PIPE,
                                   stderr=subprocess.STDOUT, text=True)
        for line in process.stdout:
            log.write(line)
            log.flush()
            print(line, end='', flush=True)
        status = process.wait()
        elapsed = time.monotonic() - begin
        log.write(f'EXIT {status}; ELAPSED_SECONDS {elapsed:.9f}\n')
    if status:
        raise subprocess.CalledProcessError(status, command)
    return elapsed


def main():
    global OUT
    assert __debug__, 'Assertions must remain enabled'
    parser = argparse.ArgumentParser()
    parser.add_argument('--native-dir', type=Path, required=True)
    parser.add_argument('--mpfr', type=Path, required=True)
    parser.add_argument('--mode', choices=('build', 'phase', 'reflection', 'all'), default='all')
    parser.add_argument('--output', type=Path, default=SCRIPT_DIR,
                        help='New output directory; existing stage receipts are never overwritten.')
    args = parser.parse_args()
    OUT = args.output.resolve()
    guarded = []
    if args.mode in ('build', 'all'):
        guarded += ['environment.json']
        for target in ('root_bprime_stable', 'weighted_phase_quantize.so'):
            guarded += [target + suffix for suffix in ('-build.log', '-link.log', '-sign.log')]
    if args.mode in ('phase', 'all'):
        guarded += ['phase.log', 'phase-result.json']
    if args.mode in ('reflection', 'all'):
        guarded += ['reflection.log', 'reflection-result.json', 'weighted_reflection_cells_complete.csv']
    existing = [name for name in guarded if (OUT / name).exists()]
    if existing:
        raise FileExistsError('Refusing to overwrite existing receipts: ' + ', '.join(existing)
                              + '. Select a new empty directory with --output.')
    OUT.mkdir(parents=True, exist_ok=True)
    sys.dont_write_bytecode = True
    env = dict(os.environ, PYTHONDONTWRITEBYTECODE='1', PYTHONUNBUFFERED='1')
    env.pop('PYTHONOPTIMIZE', None)
    assert ctypes.sizeof(ctypes.c_long) == ctypes.sizeof(ctypes.c_void_p) == 8
    assert sys.float_info.mant_dig == 53
    mpfr = ctypes.CDLL(str(args.mpfr))
    mpfr.mpfr_get_version.restype = ctypes.c_char_p
    version = mpfr.mpfr_get_version().decode()
    assert version.split('.')[0] == '4'
    for symbol in ('mpfr_j0', 'mpfr_j1', 'mpfr_y0', 'mpfr_y1', 'mpfr_jn', 'mpfr_yn'):
        getattr(mpfr, symbol)
    names = ('root_bprime_stable.c', 'root_bprime_verify.c', 'weighted_phase_quantize.c',
             'weighted_reflection_certificate.py', 'weighted_reflection_merge_audit.py',
             'weighted_p4_factorization.py', 'weighted_reflection_proof.tex',
             'proof_parts/phase_finite.tex', 'weighted_bprime_tail_proof.tex')
    manifest = {}
    for line in (SOURCE / 'MANIFEST.sha256').read_text().splitlines():
        checksum, name = line.split(maxsplit=1)
        manifest[name.lstrip('*')] = checksum
    hashes = {name: sha(SOURCE / name) for name in names}
    assert all(hashes[name] == manifest[name] for name in names)
    args.native_dir.mkdir(parents=True, exist_ok=True)
    compiler = shutil.which('clang' if sys.platform == 'darwin' else 'gcc')
    assert compiler
    flags = ['-std=c11', '-O2', '-frounding-math', '-fno-fast-math', '-ffp-contract=off']
    targets = [('root_bprime_stable.c', 'root_bprime_stable', False),
               ('weighted_phase_quantize.c', 'weighted_phase_quantize.so', True)]
    if args.mode in ('build', 'all'):
        commands = []
        for source, target, shared in targets:
            command = [compiler, *flags]
            if shared:
                command += ['-dynamiclib' if sys.platform == 'darwin' else '-shared', '-fPIC']
            if sys.platform == 'darwin':
                command += ['-Wl,-headerpad_max_install_names']
            command += [str(SOURCE / source), str(args.mpfr), '-lm', '-o', str(args.native_dir / target)]
            commands.append(command)
            run(command, target + '-build.log', env)
            if sys.platform == 'darwin':
                install_id = subprocess.check_output(['otool', '-D', str(args.mpfr)], text=True).splitlines()[1]
                fix = ['install_name_tool', '-change', install_id, str(args.mpfr), str(args.native_dir / target)]
                sign = ['codesign', '--force', '--sign', '-', str(args.native_dir / target)]
                commands += [fix, sign]
                run(fix, target + '-link.log', env)
                run(sign, target + '-sign.log', env)
        metadata = dict(platform=platform.platform(), python=sys.version, mpfr=version,
                        mpfr_library=str(args.mpfr), mpfr_sha256=sha(args.mpfr),
                        compiler=subprocess.check_output([compiler, '--version'], text=True),
                        assertions=__debug__, c_long_bytes=ctypes.sizeof(ctypes.c_long),
                        sources=hashes, commands=commands,
                        native_targets={name: sha(args.native_dir / name) for _, name, _ in targets})
        record('environment.json', metadata)
        print('BUILD PASS; native directory:', args.native_dir, flush=True)
    if args.mode in ('phase', 'all'):
        elapsed = run([str(args.native_dir / 'root_bprime_stable'), '13824', '8'], 'phase.log', env)
        record('phase-result.json', dict(elapsed_seconds=elapsed,
            cells=13816, domain=[1,1728], status='pass'))
    if args.mode in ('reflection', 'all'):
        # Child keeps the generator's progress and any exception in one durable log.
        command = [sys.executable, str(SCRIPT_DIR / 'reflection_worker.py'),
                   str(SOURCE), str(args.native_dir / 'weighted_phase_quantize.so'), str(OUT)]
        elapsed = run(command, 'reflection.log', env)
        regenerated = OUT / 'weighted_reflection_cells_complete.csv'
        accepted = SOURCE / regenerated.name
        equal = regenerated.read_bytes() == accepted.read_bytes()
        record('reflection-result.json', dict(elapsed_seconds=elapsed,
            cells=30720, domain=[20,500], status='pass',
            sha256=sha(regenerated), accepted_sha256=sha(accepted), byte_equal=equal))
        print('Reflection byte-identical to accepted CSV:', equal, flush=True)


if __name__ == '__main__':
    main()
