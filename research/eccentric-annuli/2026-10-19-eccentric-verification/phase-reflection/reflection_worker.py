#!/usr/bin/env python3
"""Run the unmodified reflection algorithm with an explicit native library."""
import ctypes
import importlib.util
from pathlib import Path
import sys

assert __debug__
sys.dont_write_bytecode = True
source, library, output = map(Path, sys.argv[1:])
if (output / 'weighted_reflection_cells_complete.csv').exists():
    raise FileExistsError('Refusing to overwrite an existing reflection certificate.')


def load(name):
    spec = importlib.util.spec_from_file_location(name, source / (name + '.py'))
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def quantizer():
    lib = ctypes.CDLL(str(library))
    fn = lib.circular_phase_quantized
    fn.argtypes = [ctypes.c_ulong, ctypes.c_ulong, ctypes.c_ulong, ctypes.c_long,
                   ctypes.POINTER(ctypes.c_long), ctypes.POINTER(ctypes.c_long)]
    fn.restype = ctypes.c_int
    return lib, fn


module = load('weighted_reflection_certificate')
module.load_quantizer = quantizer
module.run(20, 500, output / 'weighted_reflection_cells_complete.csv')
audit = load('weighted_reflection_merge_audit')
audit.ROOT = output
audit.OUT = output / 'weighted_reflection_cells_complete.csv'
audit.main(final_only=True)
