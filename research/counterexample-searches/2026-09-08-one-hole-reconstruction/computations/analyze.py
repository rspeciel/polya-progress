#!/usr/bin/env python3
"""Analyze every resolved spectral jump without dropping lower bands."""
from solver import *
import bisect

LEGACY_E=97.84467902105065

def count(flat,E): return int(np.searchsorted(flat,E,side='right'))
def strict_count(flat,E): return int(np.searchsorted(flat,E,side='left'))

def analyze(path):
    meta=json.loads(path.with_suffix('.json').read_text()); z=np.load(path)
    g=meta['g']; a=float(F(meta['area'])); spec=z['eigenvalues']; free=z['free_eigenvalues']; emax=meta['emax']
    flat=np.sort(spec.ravel()); fflat=np.sort(free.ravel()); points=g*g
    # End of each floating cluster (within 1e-8 absolute); use its largest E.
    indices=np.r_[np.flatnonzero(np.diff(flat)>1e-8),len(flat)-1]
    energies=flat[indices]; keep=(energies>0)&(energies<=emax)
    energies=energies[keep]; counts=(indices[keep]+1)/points
    ratios=4*np.pi*counts/(a*energies); discrepancy=counts-a*energies/(4*np.pi)
    def value(E):
        N=count(flat,E)/points; N0=count(fflat,E)/points; budget=a*E/(4*np.pi)
        return dict(E=float(E),count=N,budget=budget,ratio=N/budget,D=N-budget,
                    exact_free_sample_count=N0,free_grid_error=N0-3.5*E/(4*np.pi),
                    hole_plus_Ritz_loss=N0-N,area_saving=(3.5-a)*E/(4*np.pi))
    ix=int(np.argmax(ratios)); best=value(energies[ix])
    # D tends to zero at E down to zero; constrain its nontrivial maximum to E>=1.
    valid=np.flatnonzero(energies>=1); dx=valid[np.argmax(discrepancy[valid])]
    best_D=max((value(1.),value(energies[dx])),key=lambda r:r['D'])
    report=dict(label=path.stem,best=best,best_D_for_E_ge_1=best_D,
                at_legacy_energy=value(LEGACY_E),at_98=value(98.),at_120=value(120.),
                first_band=[float(spec[:,0].min()),float(spec[:,0].max())],
                eigenvalue_range=[float(spec.min()),float(spec.max())],
                spatial_resolution=meta['n'],phase_grid=g,offset=meta['offset'])
    # A diagnostic center-Ritz phase-box LOWER count for continuum, conditional on
    # certifying each computed center upper bound. It is not a Ritz-band upper bound.
    rho=np.pi*np.sqrt(193)/(14*g)
    shifted=np.sort(((np.sqrt(np.maximum(spec,0))+rho)**2).ravel())
    report['phase_box_diagnostic_at_98']=dict(rho=float(rho),lower_count=strict_count(shifted,98.)/points,
                                            D=strict_count(shifted,98.)/points-a*98/(4*np.pi),certified=False)
    # Only origin grids correspond directly to the L=g torus decomposition.
    if meta['offset']==0:
        loss=8*meta['n']*g-1
        report['supercell_at_98']=dict(L=g,outer_dimension_cost=loss,
                                      K_L=strict_count(flat,98.),surviving_dimension_lower_bound=strict_count(flat,98.)-loss,
                                      required_area_budget=g*g*a*98/(4*np.pi),
                                      margin=strict_count(flat,98.)-loss-g*g*a*98/(4*np.pi),certified=False)
    phase,band=np.unravel_index(np.argmin(abs(spec-best['E'])),spec.shape)
    report['best_jump_location']=dict(phase_index=int(phase),theta=z['phases'][phase].tolist(),band_one_based=int(band+1))
    np.savez_compressed(path.with_name(path.stem+'_jumps.npz'),energies=energies,counts=counts,ratios=ratios,D=discrepancy)
    return report

def main():
    reports=[]
    for path in sorted((HERE/'data').glob('n*_g*.npz')):
        if path.stem.endswith('_jumps'): continue
        reports.append(analyze(path))
    (HERE/'analysis.json').write_text(json.dumps(reports,indent=2)+'\n')
    for r in reports:
        print(r['label'],'best',r['best'],'legacy D',r['at_legacy_energy']['D'])

if __name__=='__main__': main()
