#!/usr/bin/env python3
"""Monotone V repair, partial recheck, and exact join of preserved coverage.

Run without arguments to create and check the repair on columns 24,25,26.
Run with --join only after both the original and repaired jobs have finished.
"""
from concurrent.futures import ThreadPoolExecutor
from fractions import Fraction as F
import argparse
import hashlib
import json
from pathlib import Path
import shutil
import subprocess
import tempfile
import time

HERE=Path(__file__).resolve().parent
ROOT=HERE.parent.parent.parent
BASE=HERE/'polish43_r04.json'
PATCHED=HERE/'polish43_repaired.json'
SOURCE=ROOT/'research/all-domains/2026-10-12-doppler-coefficient-improvement/computations/verify_gradient.cpp'
RECORD=HERE/'polish43_repair_verification.json'
BASE_RECORD=HERE/'polish43_delta_1_32768_verification.json'


def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()


def exact_cost(d):
    return sum((F((3*i+1)*v[i]+(3*i+2)*v[i+1],3072*2**30)
                for v in [d['V'],*d['W']] for i in range(len(v)-1)),F())


def dominance():
    old=json.loads(BASE.read_text());new=json.loads(PATCHED.read_text())
    assert old.keys()==new.keys()
    assert all(old[k]==new[k] for k in old if k!='V')
    dif=[b-a for a,b in zip(old['V'],new['V'])]
    assert dif==[2**18 if i in (24,25) else 0 for i in range(len(dif))]
    assert exact_cost(new)-exact_cost(old)==F(49,2097152)
    return old,new


def join():
    old,new=dominance();base=json.loads(BASE_RECORD.read_text());repair=json.loads(RECORD.read_text())
    assert base['status']!='pending continuum verification'
    assert repair['status']=='all repair columns passed'
    assert sha(BASE)==base['certificate_sha256']==repair['base_certificate_sha256']
    assert sha(PATCHED)==repair['certificate_sha256']
    assert sha(SOURCE)==base['verifier_sha256']==repair['verifier_sha256']
    assert base['delta']==repair['delta']=='1/32768' and base['qbig']==repair['qbig']=='55/32'
    retained=[];coverage=[]
    for r in base['runs']:
        receipt=HERE/r['receipt'];assert sha(receipt)==r['sha256']
        if r['success']:
            assert 'VERIFIED delta=1/32768' in receipt.read_text()
            retained.append(r);coverage.extend(range(r['columns'][0],r['columns'][1]+1))
    for r in repair['runs']:
        receipt=HERE/r['receipt'];assert r['success'] and sha(receipt)==r['sha256']
        assert 'VERIFIED delta=1/32768' in receipt.read_text()
        coverage.extend(range(r['columns'][0],r['columns'][1]+1))
    assert sorted(coverage)==list(range(55)),f'Incomplete or repeated coverage: {coverage}'
    c=exact_cost(new);coefficient=4*(1-F(1,32768))/c
    record={'status':'complete continuum verification passed by monotone repair and exact coverage join',
            'certificate':PATCHED.name,'certificate_sha256':sha(PATCHED),'base_certificate':BASE.name,
            'base_certificate_sha256':sha(BASE),'verifier':str(SOURCE.relative_to(ROOT)),'verifier_sha256':sha(SOURCE),
            'driver_sha256':sha(Path(__file__)),'base_record':BASE_RECORD.name,'base_record_sha256':sha(BASE_RECORD),
            'repair_record':RECORD.name,'repair_record_sha256':sha(RECORD),'retained_base_passes':retained,
            'repair_passes':repair['runs'],'complete_column_coverage':list(range(55)),
            'dominance':'Only V knots 24 and 25 increased, each by 2^18/2^30=1/4096; every other datum identical. Nonnegative hat interpolation makes the full residual pointwise no smaller.',
            'delta':'1/32768','rho':'32767/32768','qbig':'55/32','cost':str(c),'cost_increase':'49/2097152',
            'coefficient':str(coefficient),'coefficient_decimal':float(coefficient),
            'far_field_exact_lower_bound':base['far_field_exact_lower_bound'],
            'arithmetic_scope':'IEEE binary64 and correctly rounded sqrt assumptions stated in the hashed checker source.'}
    output=HERE/'polish43_repaired_complete_verification.json'
    assert not output.exists();output.write_text(json.dumps(record,indent=2)+'\n')
    print(record['status'],'coefficient',record['coefficient_decimal'],flush=True)


def run():
    assert not RECORD.exists() and not PATCHED.exists()
    original=json.loads(BASE.read_text());d=json.loads(BASE.read_text())
    for i in (24,25):d['V'][i]+=2**18
    PATCHED.write_text(json.dumps(d)+'\n');dominance()
    base=json.loads(BASE_RECORD.read_text());assert sha(BASE)==base['certificate_sha256']
    assert sha(SOURCE)==base['verifier_sha256']
    n=len(d['V']);c=exact_cost(d)
    compiler=shutil.which('clang++') or shutil.which('c++');assert compiler
    flags=['-O2','-std=c++17','-frounding-math','-fno-fast-math','-ffp-contract=off']
    record={'status':'repair columns pending','base_certificate_sha256':sha(BASE),
            'certificate_sha256':sha(PATCHED),'verifier_sha256':sha(SOURCE),'driver_sha256':sha(Path(__file__)),
            'cost':str(c),'cost_increase':str(c-exact_cost(original)),
            'coefficient':str(4*(1-F(1,32768))/c),'delta':'1/32768','qbig':'55/32',
            'columns':[[24,24],[25,25],[26,26]],'flags':flags,
            'compiler':subprocess.check_output([compiler,'--version'],text=True)}
    RECORD.write_text(json.dumps(record,indent=2)+'\n')
    with tempfile.TemporaryDirectory(prefix='polya43-repair-') as temporary:
        build=Path(temporary);data=build/'input.txt'
        with data.open('w') as f:
            f.write(f"{n} {len(d['W'])} 33\n")
            for v in [d['V'],[0]*n]:f.write(' '.join(map(str,v))+'\n')
            for (num,den),v in zip(d['kappas'],d['W']):f.write(f'{num} {den} '+' '.join(map(str,v))+'\n')
            f.write(' '.join(map(str,d['mu']))+'\n')
        record['converted_input_sha256']=sha(data)
        exe=build/'verify43';subprocess.run([compiler,*flags,str(SOURCE),'-o',str(exe)],check=True)
        record['compiled_executable_sha256']=sha(exe);RECORD.write_text(json.dumps(record,indent=2)+'\n')
        def work(i):
            receipt=HERE/f'polish43_repaired_column_{i:02d}.txt';assert not receipt.exists()
            args=['1','32768','55','32',str(i),str(i)];tick=time.monotonic()
            with receipt.open('w') as f:
                f.write(f"Certificate SHA256: {record['certificate_sha256']}\nVerifier SHA256: {record['verifier_sha256']}\nArguments: {' '.join(args)}\n");f.flush()
                process=subprocess.run([str(exe),str(data),*args],stdout=f,stderr=subprocess.STDOUT)
                elapsed=time.monotonic()-tick;f.write(f'Exit code: {process.returncode}\nElapsed seconds: {elapsed:.3f}\n')
            success=process.returncode==0 and 'VERIFIED delta=1/32768' in receipt.read_text()
            print(f"repair column {i}: {'PASS' if success else 'UNRESOLVED'} ({elapsed:.1f}s)",flush=True)
            return {'columns':[i,i],'success':success,'receipt':receipt.name,'sha256':sha(receipt),'seconds':elapsed,'exit_code':process.returncode}
        with ThreadPoolExecutor(max_workers=3) as pool:record['runs']=list(pool.map(work,[24,25,26]))
    assert sha(BASE)==record['base_certificate_sha256'] and sha(PATCHED)==record['certificate_sha256']
    assert sha(SOURCE)==record['verifier_sha256']
    record['status']='all repair columns passed' if all(r['success'] for r in record['runs']) else 'repair unresolved'
    RECORD.write_text(json.dumps(record,indent=2)+'\n');print(record['status'],flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--join',action='store_true');a=p.parse_args()
    join() if a.join else run()
