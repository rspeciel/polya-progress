#!/usr/bin/env python3
"""Global numerical controls. Exact local controls are in check_local_exact.py."""
from solver import *

def main():
    out=HERE/'data'; out.mkdir(exist_ok=True)
    report={'status':'numerical implementation checks, not spectral enclosures'}
    theta=np.array([.371,1.137]); k=52
    m3=make_mesh(3); m6=make_mesh(6); m12=make_mesh(12)
    ws=[]; errs=[]
    for mesh in (m3,m6,m12):
        w,err,v=solve(mesh,theta,k,vectors=True)
        ws.append(w); errs.append(err)
        np.savez_compressed(out/f'control_vectors_n{mesh["n"]}.npz',theta=theta,eigenvalues=w,vectors=v)
    report['nested_3_6_12']={'largest_fine_minus_coarse':[float(np.max(ws[i+1]-ws[i])) for i in (0,1)],'errors':errs}
    assert all(x<1e-8 for x in report['nested_3_6_12']['largest_fine_minus_coarse'])
    wd,ed,_=solve(m6,theta,k,method='dense')
    report['sparse_dense_n6_max_absolute_difference']=float(max(abs(ws[1]-wd)))
    assert report['sparse_dense_n6_max_absolute_difference']<1e-7
    report['dense_inertia_counts_at_25_98_120']=[int((wd<E).sum()) for E in (25.,98.,120.)]
    K,M=matrices(m6,theta); Kr,Mr=matrices(m6,-theta); Kp,Mp=matrices(m6,theta+2*np.pi*np.array([1,-1]))
    def maxentry(A): return float(max(abs(A.data),default=0.))
    report['matrix_symmetries']={'K_Hermitian':maxentry(K-K.conj().T),'M_Hermitian':maxentry(M-M.conj().T),
                              'K_time_reversal':maxentry(Kr-K.conjugate()),'M_time_reversal':maxentry(Mr-M.conjugate()),
                              'K_phase_periodicity':maxentry(Kp-K),'M_phase_periodicity':maxentry(Mp-M)}
    assert max(report['matrix_symmetries'].values())<1e-10
    wr,_,_=solve(m6,-theta,k)
    report['independent_time_reversal_max_absolute_difference']=float(max(abs(wr-ws[1])))
    assert report['independent_time_reversal_max_absolute_difference']<1e-7
    scaled=make_mesh(3,scale=F(2)); Ks,Ms=matrices(scaled,theta); K3,M3=matrices(m3,theta)
    report['scaling']={'K_difference':maxentry(Ks-K3),'M_minus_4M_difference':maxentry(Ms-4*M3)}
    assert max(report['scaling'].values())==0.
    report['free_cell']=[]
    for n in (3,6):
        mesh=make_mesh(n,t=F(0)); fw,fe,_=solve(mesh,theta,k); exact=free_spectrum(theta,k=k)
        # At a generic phase all eigenvalues are positive; compare ordered multiplicities.
        gap=fw-exact
        assert gap.min()>-1e-8
        K0,M0=matrices(mesh,[0,0]); ones=np.ones(mesh['dim'])
        constant_residual=float(np.max(np.abs(K0@ones)))
        area_error=abs(float(np.real(ones@M0@ones))-float(F(mesh['area'])))
        report['free_cell'].append(dict(n=n,minimum_Ritz_minus_exact=float(gap.min()),
                                        maximum_first_30_error=float(gap[:30].max()),
                                        constant_matrix_residual=constant_residual,mass_area_error=area_error,
                                        errors=fe))
        assert constant_residual<1e-10 and area_error<1e-12
    # Evaluate complete dense spectrum at a small mesh, then compare every low count.
    Kd,Md=matrices(m3,theta)
    full=eigh(Kd.toarray(),Md.toarray(),eigvals_only=True,driver='gvd')
    report['complete_dense_spectrum_n3_max_low_difference']=float(max(abs(full[:k]-ws[0])))
    assert report['complete_dense_spectrum_n3_max_low_difference']<1e-7
    np.savez_compressed(out/'control_full_dense_n3.npz',theta=theta,eigenvalues=full)
    # Keep actual assembled representative matrices alongside deterministic assembly.
    save_npz(out/'control_K_n6.npz',K); save_npz(out/'control_M_n6.npz',M)
    (HERE/'global_checks.json').write_text(json.dumps(report,indent=2)+'\n')
    print(json.dumps(report,indent=2))

if __name__=='__main__': main()
