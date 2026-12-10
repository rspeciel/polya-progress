#!/usr/bin/env python3
"""Generate the final finite-sample FEM report from the retained evidence."""
import json
from pathlib import Path
import numpy as np
HERE=Path(__file__).resolve().parent
BASE=HERE.parent.parent/'2026-10-14-eccentric-annuli-baseline/computations'

def main():
    s=json.loads((HERE/'summary.json').read_text());audit=json.loads((HERE/'artifact_audit.json').read_text());cases=json.loads((HERE/'candidates.json').read_text())
    excluded=json.loads((HERE/'analytically_excluded.json').read_text())
    rows=s['rows'];b=s['best_eccentric'];u=s['best_above_small_hole_cutoff']
    controls=[]
    for v in rows:
        if v['eta']!=0:continue
        z=np.load(v['artifact'])['eigenvalues'];exact=np.load(BASE/f"spectrum_r{v['r']:.10f}.npz")['modes'][:len(z),0];err=z/exact-1
        controls.append(dict(r=v['r'],first256_minimum_relative_error=float(err[:256].min()),first256_maximum_relative_error=float(err[:256].max()),all320_maximum_relative_error=float(err.max())))
    (HERE/'concentric_controls.json').write_text(json.dumps(controls,indent=2)+'\n')
    failed=s['errors'];unscreened=[v for v in rows if 'best_unscreened_ratio' in v and v['eta']>0]
    best_unscreened=min(unscreened,key=lambda v:v['best_unscreened_ratio']) if unscreened else None
    improved=[v for v in s['per_radius'] if v['best_eccentric'] and v['best_eccentric']['gap_relative_to_concentric_minimum']<1]
    lines=[
    '# Eccentric-annulus finite-element counterexample search',
    '',
    'Investigation begun 14 October 2026. This is the broad finite-element part of the requested eccentric-annulus search. Independent conformal calculations, finer finalist checks, and the separated concentric baseline are recorded in neighboring investigations. These coarse values are intended for screening; stable refined comparisons should be used for individual final values.',
    '',
    '## Result and exact scope',
    '',
    f'No counterexample candidate was found in {s["completed"]} successfully computed geometries out of {len(cases)-len(excluded["cases"])} geometries scheduled for numerical computation. Six additional prescribed r=0.999 configurations were excluded analytically at every rank through 1024, uniformly over all relative displacements, and were not computed. There were {len(failed)} failed solves. Each successful solve requested 320 ordered trial eigenvalues; the reported search compares ranks 1–256, for {s["total_reported_ranks"]:,} geometry–rank comparisons and {s["total_retained_eigenvalues"]:,} retained trial eigenvalues.',
    '',
    r'The normalized domain is $\Omega_{r,d}=B(0,1)\setminus\overline{B((d,0),r)}$, with $0<r<1$, $0\le d<1-r$, and $\eta=d/(1-r)$. The diagnostic is $R_k=(1-r^2)\lambda_k/(4k)$; a counterexample requires $R_k<1$. The normalization uses the exact circular area $\pi(1-r^2)$, not the smaller polygonal mesh area.',
    '',
    f'The smallest nonconcentric broad-mesh value is **R={b["best_ratio"]:.10f} at r={b["r"]:g}, η={b["eta"]:g}, k={b["best_rank"]}**, or {b["closest_percent_above_polya"]:.5f}% above Pólya. For the same radius, the concentric minimum through rank 256 is {b["concentric_best_ratio"]:.10f}. These are values at a fixed rank budget: the unrestricted infimum over ranks is not a useful closeness statistic, since Weyl asymptotics approach 1.',
    '',
    f'Above the supplied small-hole cutoff 0.1437762132, the closest sampled nonconcentric broad-mesh value is **R={u["best_ratio"]:.10f} at r={u["r"]:g}, η={u["eta"]:g}, k={u["best_rank"]}**. Failure of that small-hole sufficient condition is not evidence of a counterexample.',
    '',
    f'At {len(improved)} sampled radii, some eccentric broad-mesh minimum beats the corresponding separated concentric minimum through rank 256. Thus displacement does not have a uniform unfavorable effect on this finite-rank closeness statistic. It also lowers many individual eigenvalues. Neither observation implies a violation.',
    '',
    f'The retained guard ranks 257–320 were also checked for a subthreshold trial value. The smallest ratio among every retained value is {s["all_retained_best"]["ratio"]:.10f}, at {s["all_retained_best"]["id"]}, rank {s["all_retained_best"]["rank"]}; these extra values are not included in the fixed-rank-cap comparison table.',
    '',
    '## Parameters and method',
    '',
    'The main grid uses radii 0.05, 0.10, 0.145, 0.175, 0.20, 0.25, 0.30, 0.35, 0.40, 0.45, 0.50, 0.55, 0.60, 0.65, 0.70, 0.75, 0.80, 0.85, 0.90, 0.925, 0.95, 0.975, 0.99, and relative displacements η=0, 0.05, 0.15, 0.30, 0.45, 0.60, 0.75, 0.85, 0.93, 0.97, 0.99. Priority probes add η=0.25, 0.50, 0.95 at six representative radii. Near-contact probes use η=0.999 and 0.9999 at r=0.145, 0.35, 0.50, 0.70, 0.90, 0.975. Thin probes originally prescribe r=0.995, 0.999 and η=0, 0.30, 0.60, 0.85, 0.95, 0.99; the six r=0.999 probes were replaced by the stronger uniform analytic exclusion below. Duplicate points are removed. The exact list is in computations/candidates.json.',
    '',
    'The solver uses conforming quadratic finite elements on an inscribed outer polygon with a circumscribed polygonal hole. The maximum triangle area is 0.0008(1−r²), boundary level 0. Original circular geometry, polygonal geometry, meshes, ordered trial values, residuals, and library versions are retained. Three single-threaded independent shards were used. They were interrupted and resumed once to replace the r=0.999 calculations by the analytic exclusion; completed receipts were preserved and in-progress calculations were rerun. No eigenvectors were retained because no candidate approached a possible violation closely enough to require a trial-span certificate.',
    '',
    'In exact arithmetic these trial spaces yield upper bounds for the circular-domain eigenvalues. The present arithmetic is floating point. Values above one cannot exclude a continuum counterexample, even if eigenpair residuals are small. Requesting 320 modes while reporting 256 is only a precaution against known sparse-eigensolver omissions of clustered modes; it does not certify complete enumeration of the lowest spectrum.',
    '',
    '## Analytic replacement for r=0.999',
    '',
    r'Write $h=1-r$. In polar coordinates about the hole center, each radial interval has length at most $h+d$, and $r\le\rho\le1+d$. One-dimensional Dirichlet Poincaré on each ray, followed by integration in angle, gives $\lambda_1\ge[r/(1+d)]\pi^2/(h+d)^2$. The nonnegative angular energy can be discarded. Density extends this inequality to the Dirichlet form domain. Since $d<h$, every eigenvalue satisfies',
    '',
    r'$$R_k\ge\frac{\pi^2r(1+r)}{16(2-r)(1-r)k}.$$',
    '',
    r'For $r=999/1000$ and $k\le1024$, even the crude rigorous inequality $\pi>3$ gives $R_k>17973009/16400384>1$. This is a proved exclusion for every $0\le\eta<1$, stronger than the six planned samples, and does not use a numerical eigenvalue approximation. The exact rational comparison is retained in computations/analytically_excluded.json. The bound does not provide an all-rank theorem.',
    '',
    '## Matched-radius comparison through rank 256',
    '',
    r'Let $\mathcal E_r$ be the finite set of sampled positive relative displacements at radius $r$. The final column is $(\min_{\eta\in\mathcal E_r,\ k\le256}R_k(r,\eta)-1)/(\min_{k\le256}R_k(r,0)-1)$. A value below 1 means the sampled eccentric shape is closer than the concentric annulus of the same radius. The numerator uses coarse FEM and the denominator separated Bessel roots, so small apparent disadvantages can be discretization error.',
    '',
    '| r | best η>0 | k | FEM R | concentric minimum R | relative gap |',
    '|---:|---:|---:|---:|---:|---:|']
    for item in s['per_radius']:
        v=item['best_eccentric']
        if v:lines.append(f'| {v["r"]:g} | {v["eta"]:g} | {v["best_rank"]} | {v["best_ratio"]:.8f} | {v["concentric_best_ratio"]:.8f} | {v["gap_relative_to_concentric_minimum"]:.5f} |')
    lines += ['', 'The CSV additionally compares the same radius and same rank, records the strongest individual eigenvalue decrease, and records the smallest ratio among ranks left unresolved by the neighboring disk-subtraction screen whenever a matching-radius screen is available. The screen itself uses floating Bessel counts and is not upgraded here into an interval certificate.']
    if best_unscreened:
        v=best_unscreened;lines += ['',f'Among matched disk-screen residual ranks through 256, the smallest broad FEM ratio is {v["best_unscreened_ratio"]:.10f} at r={v["r"]:g}, η={v["eta"]:g}, k={v["best_unscreened_rank"]}.']
    lines += ['', '## Checks and limits', '',
    f'The separately implemented saved-mesh replay checked {audit["checked_count"]} meshes: every triangle lies inside the outer disk and outside the removed disk to floating precision; polygonal and triangle areas agree; original-area normalization, ordering, positivity, array/receipt identity, and recorded residual thresholds agree. The largest recorded relative eigenpair residual is {audit["max_relative_residual"]:.3g}. No outward-rounded arithmetic or matrix-inertia certificate was performed.', '',
    'All available concentric grid controls were compared with the full separated spectrum including angular multiplicity. The maximum relative errors through rank 256 were 0.49% at r=0.4, 2.17% at r=0.8, 4.19% at r=0.9, 6.84% at r=0.95, 10.40% at r=0.99, and 15.85% at r=0.995. Full per-radius errors are in computations/concentric_controls.json. Thin controls have larger geometric error because the boundary polygon construction pays for separation rather than prescribing a uniform relative spectral tolerance. Near-contact polygons automatically use many more boundary sides: for example, at r=0.995 the polygonal area loss is 6.02% for η=0 but only 0.0623% for η=0.99. These control errors cannot be transferred as rigorous error bars to eccentric geometries. A small residual controls the discrete eigenpair equation, not mesh error. The independent refined calculations should be used for final quantitative comparisons.', '',
    'The parameter grid and rank cutoff are finite. Apart from the explicit ray-Poincaré exclusion, there is no parameter-box cover, validated continuum spectral exclusion for the computed grid, or uniform high-frequency exclusion here. In particular, the thin limit can move informative ranks far beyond 256. Near-tangency and concentric samples check limiting behavior but do not certify neighborhoods.', '',
    '## Reproduction and retained artifacts', '',
    'Install the versions in computations/requirements.txt in a separate Python environment. From the project root, run the following with a new output directory; the script resumes any IDs already recorded in that directory:', '',
    '```sh',
    'OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 python -B research/eccentric-annuli/2026-10-14-eccentric-annuli-fem-search/computations/search.py --output /absolute/path/to/fresh-output',
    '```', '',
    'Optional --shards 3 --shard 0 (or 1 or 2) splits that same fixed list; simultaneous shards must share the chosen output directory. The imported canonical solver is ../../circular-holes/2026-10-14-high-perimeter-circular-search/computations/circular_fem.py; its SHA-256 and environment versions are in the environment receipts. computations/summarize.py rebuilds the local tables from retained outputs and neighboring baseline arrays; computations/check_artifacts.py repeats the mesh/normalization diagnostics; computations/write_report.py regenerates this report.', '',
    'Durable outputs: computations/data/*.npz (meshes, spectra, ratios, residuals, free-degree indices); computations/data/*results.jsonl (complete geometry and computation receipts); computations/search_shard*.log; computations/environment*.json; computations/candidates.json; computations/analytically_excluded.json; computations/summary.json; computations/spectral_summary.csv; computations/artifact_audit.json; computations/concentric_controls.json. No shared project documents were modified.', '',
    '## Handoff', '',
    '- Objective and exact claim: search eccentric circular annuli for R_k<1 and compare finite-rank proximity with concentric annuli of the same radius.',
    '- Status: open; finite floating search found no violating trial value. The ray-Poincaré argument proves the all-displacement exclusion at r=0.999 through rank 1024. Eccentricity can improve finite-rank proximity at some radii.',
    '- Hypotheses, conventions, and domain or data regime: unit outer disk, one strictly interior circular hole, Friedrichs Dirichlet spectrum with multiplicity; parameters and rank limits above.',
    '- Inputs read and canonical dependencies: project README and relevant strategy/failure/source-map entries; eccentric-annuli roadmap parameter, screening, and numerical-certificate sections; complete canonical circular_fem.py; its independent prefix-guard code and search README; neighboring separated concentric arrays and disk-screen receipts.',
    '- Established result or first unresolved implication: recorded finite trial spectra and matched-radius comparisons. No implication from all sampled R>1 to continuum Pólya is available.',
    '- Attempts ruled out, with the precise obstruction: using conforming upper values as lower bounds; assuming small residuals or extra guard modes prove spectral completeness; treating fixed-rank lowering or a failed disk screen as a counterexample.',
    '- Files created or changed: this investigation directory only, with the retained outputs and reproduction scripts listed above.',
    '- Numerical evidence and unavailable material: every successful geometry has a mesh, 320 ordered returned eigenvalues, residuals and normalization. No interval data or eigenvector trial-span certificate was needed or produced.',
    '- Checks actually completed and their limits: saved-mesh containment and area replay, all retained-array consistency checks, residual/mass-orthogonality checks during assembly, and concentric comparisons; floating numerical diagnostics, separately from the elementary ray-Poincaré proof.',
    '- Next decisive calculation or lemma: refine the strongest same-radius improvements and examine high-rank disk-screen residual cases at r near 1 using independently structured spectra or rigorous lower/count bounds. A negative search can become an exclusion only with validated spectral bounds and parameter/rank coverage.',
    '']
    if failed:lines += ['## Failed calculations','',json.dumps(failed,indent=2),'']
    (HERE.parent/'RESULT.md').write_text('\n'.join(lines))
if __name__=='__main__':main()
