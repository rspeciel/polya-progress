"""Validate the non-certified libm choices at every coarse disk input.

cbrt/sqrt choose the bulk cutoff and initial block length; their values never
enter a phase bound. All required consequences of these choices are checked
here for every quarter-grid node used by the 5000..65536 certificate.
"""
import ctypes as C
import ctypes.util
import json
import math

library=ctypes.util.find_library('m')
libm=C.CDLL(library)
for name in ('cbrt','sqrt'):
    fn=getattr(libm,name)
    fn.argtypes=[C.c_double]
    fn.restype=C.c_double
# C's FE_TONEAREST is zero on the audited Apple/ARM and Linux/x86 platforms.
libm.fesetround.argtypes=[C.c_int]
assert libm.fesetround(0)==0

smallest_gap=None
largest_block=0
nodes=0
for unit in range(5000*4,65536*4+1):
    t=unit/4
    assert int(4*t)==unit
    cube_root=libm.cbrt(t)
    square_root=libm.sqrt(t)
    assert math.isfinite(cube_root) and math.isfinite(square_root)
    last=math.ceil(t)-1
    bulk=max(0,min(last,math.floor(t-4*cube_root)))
    block=max(1,math.ceil(square_root))
    assert 0<bulk+1<t
    assert 1<=block<=256
    # The fraction of a grid step is exact; these are exact integer checks.
    gap_units=unit-4*(bulk+1)
    assert gap_units>0
    smallest_gap=gap_units if smallest_gap is None else min(smallest_gap,gap_units)
    largest_block=max(largest_block,block)
    nodes+=1

print(json.dumps({
    'status':'passed',
    'library':library,
    'quarter_grid_nodes_checked':nodes,
    'smallest_bulk_endpoint_gap_in_quarter_units':smallest_gap,
    'largest_initial_block_length':largest_block,
    'effect':'all chosen block endpoints lie strictly below the turning point',
},indent=2))
