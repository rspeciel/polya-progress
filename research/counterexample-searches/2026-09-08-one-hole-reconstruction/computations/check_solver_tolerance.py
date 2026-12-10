#!/usr/bin/env python3
"""Recheck the worst residual and maximizing jump on the largest spatial mesh."""
from solver import *
from analyze import analyze

def main():
    z=np.load(HERE/'data/n24_g13.npz'); report=analyze(HERE/'data/n24_g13.npz')
    worst=int(np.argmax(z['residuals'])); best=report['best_jump_location']['phase_index']
    mesh=make_mesh(24); results=[]
    for index in sorted({worst,best}):
        phase=z['phases'][index]; w,err,v=solve(mesh,phase,tol=1e-13,vectors=True)
        difference=float(np.max(abs(w-z['eigenvalues'][index])))
        row=dict(phase_index=index,theta=phase.tolist(),tightened_tolerance=1e-13,
                 original_max_relative_residual=float(z['residuals'][index]),
                 tightened_errors=err,maximum_eigenvalue_change=difference,
                 maximum_change_in_window=float(np.max(abs(w-z['eigenvalues'][index])[w<=120.])))
        assert difference<1e-7
        results.append(row)
        np.savez_compressed(HERE/'data'/f'tolerance_n24_phase{index}.npz',phase=phase,eigenvalues=w,vectors=v)
    out=dict(status='targeted floating-point eigensolver sensitivity; no error enclosure',
             worst_residual_phase=worst,best_jump_phase=best,results=results)
    (HERE/'tolerance_checks.json').write_text(json.dumps(out,indent=2)+'\n')
    print(json.dumps(out,indent=2))

if __name__=='__main__': main()
