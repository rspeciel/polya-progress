#!/usr/bin/env python3
"""Independent execution of the core finite-radius Arb disk screen."""
from pathlib import Path
import importlib.util,json,hashlib,time
here=Path(__file__).resolve().parent
owner=here.parents[1]/'2026-10-14-eccentric-annuli-baseline/computations'
source=owner/'certify_disk_screen.py'
spec=importlib.util.spec_from_file_location('screen_certificate',source)
module=importlib.util.module_from_spec(spec);spec.loader.exec_module(module)
prior=json.loads((owner/'certified_disk_screen_core.json').read_text())
assert hashlib.sha256(source.read_bytes()).hexdigest()==prior['script_sha256']
start=time.time()
roots,n=module.root_catalog(prior['frequency_cutoff'])
assert roots==prior['root_brackets']
counts=module.count_bounds(roots,[x['r_exact'] for x in prior['counts']],prior['cap'])
assert counts==prior['counts']
assert all(x['screened_ranks']==prior['cap'] for x in counts)
out={'status':'core screen independently replayed; exact count results identical',
     'source_sha256':prior['script_sha256'],'sign_evaluations':n,
     'counts':counts,'elapsed_seconds':time.time()-start}
(here/'screen_replay.json').write_text(json.dumps(out,indent=2)+'\n')
print(json.dumps(out),flush=True)
