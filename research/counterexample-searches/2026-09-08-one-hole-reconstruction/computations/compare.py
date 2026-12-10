#!/usr/bin/env python3
"""Cross-run comparisons and diagnostic plots; empirical changes are not bounds."""
from solver import *
from analyze import analyze, LEGACY_E
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

def load(n,g): return np.load(HERE/'data'/f'n{n}_g{g}.npz')

def objective(spec,energies):
    flat=np.sort(spec.ravel()); a=float(F(139657,40000)); total=len(spec)
    counts=np.searchsorted(flat,energies,side='right')/total
    return counts-a*energies/(4*np.pi)

def main():
    reports=json.loads((HERE/'analysis.json').read_text()); indexed={r['label']:r for r in reports}
    out={'status':'empirical refinement diagnostics; no continuum or phase error enclosure'}
    out['historical_reproduction']=[]
    for n,ratio,E,N in ((4,.9762547705762405,24.71651199100398,6.704142011834319),
                         (6,.9825276566847305,97.84467902105065,26.71005917159763)):
        current=indexed[f'n{n}_g13']['best']
        row=dict(n=n,g=13,energy_error=current['E']-E,ratio_error=current['ratio']-ratio,
                 count_error=current['count']-N)
        assert abs(row['energy_error'])<1e-7 and abs(row['ratio_error'])<1e-9 and row['count_error']==0.
        out['historical_reproduction'].append(row)
    out['nested_spatial']=[]
    for n,f,g in ((3,6,13),(6,12,13),(12,24,13),(6,12,26)):
        if f'n{f}_g{g}' not in indexed: continue
        coarse=load(n,g)['eigenvalues']; fine=load(f,g)['eigenvalues']
        delta=fine-coarse
        assert delta.max()<1e-7
        mask=coarse<=120
        out['nested_spatial'].append(dict(coarse_n=n,fine_n=f,g=g,largest_fine_minus_coarse=float(delta.max()),
                                         largest_absolute_change_below_120=float(np.max(abs(delta[mask]))),
                                         largest_relative_change_below_120=float(np.max(abs(delta[mask])/fine[mask])),
                                         mean_absolute_change_below_120=float(np.mean(abs(delta[mask])))))
    out['shared_phase_consistency']=[]
    for n,g,f in ((6,13,26),(12,13,26),(12,26,52)):
        if f'n{n}_g{f}' not in indexed: continue
        old=load(n,g)['eigenvalues']; new=load(n,f)['eigenvalues'].reshape(f,f,-1)[::f//g,::f//g].reshape(old.shape)
        diff=float(np.max(abs(new-old)))
        out['shared_phase_consistency'].append(dict(n=n,coarse_g=g,fine_g=f,max_absolute_difference=diff))
        assert diff<1e-7
    out['max_discrepancy_for_fixed_energies']={}
    Es=np.array([1.,3.5,10.,25.,50.,75.,95.,97.,LEGACY_E,98.,100.,110.,120.])
    for r in reports:
        z=load(r['spatial_resolution'],r['phase_grid'])
        out['max_discrepancy_for_fixed_energies'][r['label']]={'energies':Es.tolist(),'D':objective(z['eigenvalues'],Es).tolist()}
    if 'n12_g52' in indexed:
        spec=load(12,52)['eigenvalues'].reshape(52,52,-1)
        e_best=indexed['n12_g52']['best']['E']; shifted=[]
        for i,j in ((0,0),(0,1),(1,0),(1,1)):
            ss=spec[i::2,j::2].reshape(676,-1); flat=np.sort(ss.ravel())
            ix=np.r_[np.flatnonzero(np.diff(flat)>1e-8),len(flat)-1]; valid=(flat[ix]>0)&(flat[ix]<=120)
            ee=flat[ix][valid]; counts=(ix[valid]+1)/676
            rr=4*np.pi*counts/(float(F(139657,40000))*ee); b=np.argmax(rr)
            shifted.append(dict(offset=[i/2,j/2],best_ratio=float(rr[b]),best_energy=float(ee[b]),
                                D_at_98=float(objective(ss,np.array([98.]))[0]),
                                D_at_common_fine_best=float(objective(ss,np.array([e_best]))[0])))
        out['four_interlaced_g26_grids']=shifted
    (HERE/'refinement_checks.json').write_text(json.dumps(out,indent=2)+'\n')
    plt.rcParams.update({'font.size':10,'axes.spines.top':False,'axes.spines.right':False})
    fig,axs=plt.subplots(2,2,figsize=(12,8),constrained_layout=True)
    grid=np.linspace(.05,120,12000)
    selections=[(6,26),(12,26),(12,52)]
    for n,g in selections:
        label=f'n{n}_g{g}'
        if label not in indexed: continue
        z=load(n,g); D=objective(z['eigenvalues'],grid)
        axs[0,0].plot(grid,D,label=f'n={n}, g={g}',lw=.8)
    axs[0,0].axhline(0,color='black',lw=1); axs[0,0].set(xlabel='Energy E',ylabel='Sampled Ritz discrepancy D(E)',title='Full count: 0 < E ≤ 120',ylim=(-1.05,.04)); axs[0,0].legend()
    zoom=np.linspace(94,101,4000)
    for n,g in ((6,13),(12,13),(24,13)):
        if f'n{n}_g{g}' not in indexed: continue
        axs[0,1].plot(zoom,objective(load(n,g)['eigenvalues'],zoom),label=f'n={n}, g={g}',lw=.9)
    axs[0,1].axhline(0,color='black',lw=1); axs[0,1].set(xlabel='Energy E',ylabel='Sampled Ritz discrepancy D(E)',title='Spatial refinement at fixed phases'); axs[0,1].legend()
    for n,g in ((12,13),(12,26),(12,52)):
        if f'n{n}_g{g}' not in indexed: continue
        axs[1,0].plot(zoom,objective(load(n,g)['eigenvalues'],zoom),label=f'n={n}, g={g}',lw=.9)
    axs[1,0].axhline(0,color='black',lw=1); axs[1,0].set(xlabel='Energy E',ylabel='Sampled Ritz discrepancy D(E)',title='Phase refinement at fixed trial space'); axs[1,0].legend()
    ax=axs[1,1]; a=float(F(139657,40000))
    if 'n12_g52' in indexed:
        r=indexed['n12_g52']['best']; zz=load(12,52); ff=np.sort(zz['free_eigenvalues'].ravel())
        Nfree=np.searchsorted(ff,grid,side='right')/(52*52)
        loss=Nfree-(objective(zz['eigenvalues'],grid)+a*grid/(4*np.pi))
        ax.plot(grid,loss,label='Observed hole + Ritz count loss',lw=.8)
        ax.plot(grid,(3.5-a)*grid/(4*np.pi),label='Exact area saving',lw=1.5)
    ax.set(xlabel='Energy E',ylabel='States per cell',title='Observed cost versus available area gain',ylim=(0,.8)); ax.legend()
    fig.suptitle('One triangular Dirichlet hole per periodic cell — numerical evidence',fontsize=14)
    fig.savefig(HERE/'discrepancy.png',dpi=170); fig.savefig(HERE/'discrepancy.pdf'); plt.close(fig)
    mesh=make_mesh(6); fig,ax=plt.subplots(figsize=(7,5))
    for tri in mesh['triangles']:
        pts=np.array([[float(2*p[0]+p[1]),float(F(7,4)*p[1])] for p in (*tri,tri[0])])
        ax.plot(pts[:,0],pts[:,1],color='#829bb0',lw=.35)
    hole=np.array([[1,301/600],[1.07,749/1200],[.93,749/1200]])
    ax.fill(hole[:,0],hole[:,1],color='#ae3b3b'); ax.set_aspect('equal')
    ax.set(xlabel='x',ylabel='y',title='Exact candidate geometry and reconstructed n=6 mesh')
    fig.tight_layout(); fig.savefig(HERE/'geometry.png',dpi=170); fig.savefig(HERE/'geometry.pdf'); plt.close(fig)
    print(json.dumps(out,indent=2))

if __name__=='__main__': main()
