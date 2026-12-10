#!/usr/bin/env python3
"""Check the retained numerical files and eight-run accounting. Standard library only.

Archive CRCs detect file corruption. This does not authenticate historical bytes,
recompute array arithmetic, or provide mathematical or spectral certification.
Use verify_counts.py for the separate numerical array/count checks.
"""
import argparse
import json
from pathlib import Path
import zipfile


HERE = Path(__file__).resolve().parent
PARAMETERS = ((3, 13), (4, 13), (6, 13), (6, 26),
              (12, 13), (12, 26), (12, 52), (24, 13))
CONTROLS = {
    'control_K_n6', 'control_M_n6', 'control_full_dense_n3',
    'control_vectors_n3', 'control_vectors_n6', 'control_vectors_n12',
    'tolerance_n24_phase33', 'tolerance_n24_phase42',
}


def require(condition, message):
    if not condition:
        raise AssertionError(message)


def main():
    argparse.ArgumentParser(description=__doc__).parse_args()
    data = HERE / 'data'
    labels = {f'n{n}_g{g}' for n, g in PARAMETERS}
    expected_arrays = labels | {name + '_jumps' for name in labels} | CONTROLS
    arrays = sorted(data.glob('*.npz'))
    require({path.stem for path in arrays} == expected_arrays,
            'Missing or unexpected numerical archives')
    require({path.stem for path in data.glob('n*_g*.json')} == labels,
            'Missing or unexpected run metadata')
    for path in arrays:
        with zipfile.ZipFile(path) as archive:
            require(archive.testzip() is None, f'{path.name}: CRC failure')
            if path.stem in labels:
                require(set(archive.namelist()) == {
                    'phases.npy', 'eigenvalues.npy', 'free_eigenvalues.npy',
                    'residuals.npy', 'mass_orthogonality.npy',
                }, f'{path.name}: missing or unexpected arrays')

    runs = []
    for n, g in PARAMETERS:
        label = f'n{n}_g{g}'
        run = json.loads((data / (label + '.json')).read_text())
        expected = dict(n=n, g=g, offset=0.0, emax=120.0, k=52,
                        area='139657/40000', dof=26*n*n-3*n-1,
                        triangles=13*n*n, phase_points=g*g,
                        solves=(g*g + (1 if g % 2 else 4)) // 2)
        for key, value in expected.items():
            require(run[key] == value, f'{label}: inconsistent {key}')
        require(run['minimum_guard_count'] >= 5, f'{label}: insufficient guards')
        require(run['smallest_last_eigenvalue'] > run['emax'],
                f'{label}: missing guard coverage')
        mesh = json.loads((data / f'mesh_n{n}.json').read_text())
        require(mesh['n'] == n and mesh['dim'] == run['dof']
                and len(mesh['p2_elements']) == run['triangles'],
                f'{label}: inconsistent mesh metadata')
        runs.append(run)
    analysis = json.loads((HERE / 'analysis.json').read_text())
    require(len(analysis) == len(labels)
            and {row['label'] for row in analysis} == labels,
            'Analysis and completed runs differ')
    auxiliary = list(HERE.rglob('__pycache__')) + list(HERE.rglob('*.pyc'))
    require(not auxiliary, f'Auxiliary files found: {auxiliary}')
    report = dict(
        status='passed', completed_runs=len(runs),
        numerical_archives_crc_checked=len(arrays),
        sampled_phase_points=sum(r['phase_points'] for r in runs),
        actual_fiber_solves=sum(r['solves'] for r in runs),
        stored_Ritz_eigenvalues=sum(r['phase_points']*r['k'] for r in runs),
        minimum_guard_count=min(r['minimum_guard_count'] for r in runs),
        maximum_stored_relative_residual=max(r['max_relative_residual'] for r in runs),
        maximum_stored_mass_orthogonality_error=max(r['max_mass_orthogonality'] for r in runs),
        auxiliary_files_found=0,
        scope='Current file completeness, CRC integrity and metadata accounting only; '
              'no array recomputation, historical authentication or spectral certification.',
    )
    print(json.dumps(report, indent=2))


if __name__ == '__main__':
    main()
