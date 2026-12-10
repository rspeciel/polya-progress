"""Standard-library integrity verifier; this does not certify numerical spectra."""
import hashlib
import json
from pathlib import Path
import zipfile


def main():
    here=Path(__file__).resolve().parent
    manifest=json.loads((here/'MANIFEST.json').read_text())
    for relative,digest in manifest['sha256'].items():
        path=here/relative
        assert path.is_file(),relative
        assert hashlib.sha256(path.read_bytes()).hexdigest()==digest,relative
    expected=manifest['campaign_cases']
    assert len(expected)==18 and len(set(expected))==18
    for name in expected:
        row=json.loads((here/'data'/(name+'.json')).read_text())
        assert row['dimension']==(row['P']+1)*(row['P']+2)//2
        assert row['guard_count']==row['dimension']-row['kmax']>0
        with zipfile.ZipFile(here/'data'/(name+'.npz')) as archive:
            assert archive.testzip() is None
            assert set(archive.namelist())=={'eigenvalues.npy','ratios.npy'}
    screen=json.loads((here/'data/screen_certificate.json').read_text())
    assert screen['all_exact_checks_passed'] and screen['certified_contiguous_ranks']==[1,139]
    assert len(screen['cases'])==140
    assert screen['certificate_script_sha256']==hashlib.sha256((here/'screen_certificate.py').read_bytes()).hexdigest()
    for i,row in enumerate(screen['cases'],1):
        assert row['rank']==i and row['both_truncations_agree'] and row['all_endpoint_signs_nonzero']
        assert (row['disk_count']<i)==(i<=139)
    assembly=json.loads((here/'data/exact_assembly_check.json').read_text())
    assert assembly['all_checks_passed'] and assembly['case_count']==18
    assert assembly['solver_sha256']==hashlib.sha256((here/'solver.py').read_bytes()).hexdigest()
    analysis=json.loads((here/'data/analysis.json').read_text())
    assert analysis['completed_runs']==18 and analysis['all_tested_ratios_above_one']
    assert not list(here.rglob('__pycache__'))
    print(json.dumps({'payload_files_verified':len(manifest['sha256']),
        'spectrum_pairs':len(expected),'exact_screen_ranks':139,
        'exact_small_assembly_cases':18,
        'scope':'Integrity and recorded arithmetic consistency; rerun exact checker for the proof.'},indent=2))


if __name__=='__main__':
    main()
