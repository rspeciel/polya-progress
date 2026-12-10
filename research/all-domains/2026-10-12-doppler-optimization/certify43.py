#!/usr/bin/env python3
"""Exact metadata and complete partitioned continuum checking of frozen polish43.

Uses the root investigation's explicit outward-rounded checker with G=0.
Each requested tolerance has separate durable receipts; failures are retained.
The compiled executable and converted input are temporary, with hashes recorded.
"""
import argparse
from concurrent.futures import ThreadPoolExecutor, as_completed
from fractions import Fraction as F
import hashlib
import json
from pathlib import Path
import shutil
import subprocess
import tempfile
import time

HERE=Path(__file__).resolve().parent
ROOT=HERE.parent.parent.parent


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    pa=argparse.ArgumentParser();pa.add_argument('--delta-den',type=int,default=32768)
    a=pa.parse_args();assert a.delta_den>0 and a.delta_den&(a.delta_den-1)==0
    path=HERE/'polish43_r04.json'
    source=ROOT/'research/all-domains/2026-10-12-doppler-coefficient-improvement/computations/verify_gradient.cpp'
    d=json.loads(path.read_text());n=len(d['V'])
    assert (d['scale'],d['h_num'],d['h_den'],d['hs_num'],d['hs_den'])==(30,1,32,1,32)
    assert len(d['mu'])==33 and len(d['W'])==len(d['kappas'])==43 and 'G' not in d
    compact=[d['V'],[0]*n,*d['W']]
    assert all(len(v)==n and v[-1]==0 for v in compact)
    assert all(type(x) is int and 0<=x<2**52 for v in [*compact,d['mu']] for x in v)
    assert min(d['mu'])>0
    for num,den in d['kappas']:
        assert type(num) is int and type(den) is int and 0<den<=256 and den&(den-1)==0 and abs(num)<=16*den
    costs=[sum((F((3*i+1)*v[i]+(3*i+2)*v[i+1],3072*2**30) for i in range(n-1)),F()) for v in compact]
    cost=sum(costs,F());delta=F(1,a.delta_den);coefficient=4*(1-delta)/cost
    old=F(2198486384640,716879970431);tightened=F(2198595436544,716879970431)
    assert coefficient>old
    qbig=F(55,32);mumin=F(min(d['mu']),2**30)
    if mumin*(qbig*qbig-1)-1 < -delta:qbig=F(2)
    far=mumin*(qbig*qbig-1)-1;assert far>=-delta
    nq=int(32*qbig);assert nq==32*qbig
    intervals=[(i,min(i+2,nq-1)) for i in range(0,nq,3)]
    assert [j for lo,hi in intervals for j in range(lo,hi+1)]==list(range(nq))
    compiler=shutil.which('clang++') or shutil.which('c++');assert compiler
    flags=['-O2','-std=c++17','-frounding-math','-fno-fast-math','-ffp-contract=off']
    tag=f'polish43_delta_1_{a.delta_den}'
    out=HERE/f'{tag}_verification.json'
    assert not out.exists(),f'Refusing to overwrite existing receipt {out}'
    started=time.monotonic()
    record={'status':'pending continuum verification','certificate':str(path.relative_to(ROOT)),
            'verifier':str(source.relative_to(ROOT)),'certificate_sha256':sha(path),
            'verifier_sha256':sha(source),'driver_sha256':sha(Path(__file__)),
            'cost':str(cost),'V_cost':str(costs[0]),'G_cost':'0','W_cost':str(sum(costs[2:],F())),
            'delta':str(delta),'rho':str(1-delta),'coefficient':str(coefficient),
            'coefficient_decimal':float(coefficient),'old_coefficient':str(old),
            'gain_over_old':str(coefficient-old),'gain_over_tightened':str(coefficient-tightened),
            'qbig':str(qbig),'mu_min':str(mumin),'far_field_exact_lower_bound':str(far),
            'columns':intervals,'flags':flags,'max_workers':4,
            'compiler':subprocess.check_output([compiler,'--version'],text=True),'runs':[]}
    out.write_text(json.dumps(record,indent=2)+'\n')
    with tempfile.TemporaryDirectory(prefix='polya43-verify-') as temporary:
        build=Path(temporary);data=build/'input.txt'
        with data.open('w') as f:
            f.write(f"{n} {len(d['W'])} 33\n")
            for v in compact[:2]:f.write(' '.join(map(str,v))+'\n')
            for (num,den),v in zip(d['kappas'],d['W']):f.write(f'{num} {den} '+' '.join(map(str,v))+'\n')
            f.write(' '.join(map(str,d['mu']))+'\n')
        record['converted_input_sha256']=sha(data)
        exe=build/'verify43';subprocess.run([compiler,*flags,str(source),'-o',str(exe)],check=True)
        record['compiled_executable_sha256']=sha(exe)
        out.write_text(json.dumps(record,indent=2)+'\n')
        def run(columns):
            lo,hi=columns;receipt=HERE/f'{tag}_columns_{lo:02d}_{hi:02d}.txt'
            assert not receipt.exists(),f'Refusing to overwrite {receipt}'
            args=['1',str(a.delta_den),str(qbig.numerator),str(qbig.denominator),str(lo),str(hi)]
            tick=time.monotonic()
            with receipt.open('w') as f:
                f.write(f"Certificate SHA256: {record['certificate_sha256']}\nVerifier SHA256: {record['verifier_sha256']}\n")
                f.write('Arguments: '+' '.join(args)+'\n');f.flush()
                process=subprocess.run([str(exe),str(data),*args],stdout=f,stderr=subprocess.STDOUT)
                elapsed=time.monotonic()-tick
                f.write(f'Exit code: {process.returncode}\nElapsed seconds: {elapsed:.3f}\n')
            success=process.returncode==0 and f'VERIFIED delta=1/{a.delta_den}' in receipt.read_text()
            print(f"columns {lo}-{hi}: {'PASS' if success else 'UNRESOLVED'} ({elapsed:.1f}s)",flush=True)
            return {'columns':[lo,hi],'success':success,'receipt':receipt.name,'sha256':sha(receipt),'seconds':elapsed,'exit_code':process.returncode}
        with ThreadPoolExecutor(max_workers=4) as executor:
            pending=[executor.submit(run,cols) for cols in intervals]
            for finished in as_completed(pending):
                record['runs'].append(finished.result());record['runs'].sort(key=lambda v:v['columns'])
                record['elapsed_seconds']=time.monotonic()-started;out.write_text(json.dumps(record,indent=2)+'\n')
    assert sha(path)==record['certificate_sha256'] and sha(source)==record['verifier_sha256']
    assert len(record['runs'])==len(intervals)
    assert [j for v in record['runs'] for j in range(v['columns'][0],v['columns'][1]+1)]==list(range(nq))
    record['elapsed_seconds']=time.monotonic()-started
    record['status']='complete continuum verification passed' if all(r['success'] for r in record['runs']) else 'unresolved: not a certified witness'
    out.write_text(json.dumps(record,indent=2)+'\n')
    print(record['status'],'coefficient',record['coefficient_decimal'],flush=True)
    assert all(r['success'] for r in record['runs'])


if __name__=='__main__':main()
