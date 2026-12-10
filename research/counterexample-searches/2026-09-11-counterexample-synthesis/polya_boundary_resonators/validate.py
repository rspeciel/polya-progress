import os
os.environ.setdefault('OPENBLAS_NUM_THREADS','1')
os.environ.setdefault('OMP_NUM_THREADS','1')
import numpy as np,json
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import eigsh
from scipy.integrate import quad
from comb_dtn import sine_fourier,dt_diag,dt_off,rectangle_count,strip_count
from brick_network import Brick,setup,core_dtn


def primitive_counts(gm,E,J,N,theta):
    s=setup(gm,J,N,E+1);core=core_dtn(gm,J,s,E)
    theta=np.asarray(theta);mats=np.repeat(core[None],len(theta),axis=0).astype(complex)
    modes=np.arange(1,J+1);ss=[slice(i*J,(i+1)*J) for i in range(6)]
    for i,j,angle,w,l in [(1,0,theta[:,0],gm.wh,2-gm.a),(5,2,theta[:,1],gm.wv,gm.h-gm.b),(4,3,theta[:,1]-theta[:,0],gm.wv,gm.h-gm.b)]:
        d=dt_diag((np.pi*modes/w)**2,E,l);o=dt_off((np.pi*modes/w)**2,E,l)
        mats[:,ss[i],ss[i]]+=np.diag(d);mats[:,ss[j],ss[j]]+=np.diag(d)
        block=np.exp(1j*angle)[:,None,None]*np.diag(o)
        mats[:,ss[i],ss[j]]+=block;mats[:,ss[j],ss[i]]+=block.conj().transpose(0,2,1)
    ev=np.linalg.eigvalsh(mats)
    sep=rectangle_count(gm.a,gm.b,E)+rectangle_count(2-gm.a,gm.wh,E)+2*rectangle_count(gm.h-gm.b,gm.wv,E)
    return (sep+(ev<0).sum(axis=1)).tolist(),float(np.min(abs(ev)))


def material(x,y,gm):
    a,b,h,wh,wv=gm.a,gm.b,gm.h,gm.wh,gm.wv
    for j in range(-2,4):
        for i in range(-2,4):
            cx=2*i+j;cy=j*h
            if abs(x-cx)<a/2 and abs(y-cy)<b/2:return True
            if cx+a/2<x<cx+2-a/2 and abs(y-cy)<wh/2:return True
            for sx in [-.5,.5]:
                if abs(x-cx-sx)<wv/2 and cy+b/2<y<cy+h-b/2:return True
    return False


def q2_spectrum(gm,n,k=75):
    h=2/n;ng=2*n;matcells=[];void=set();used=set()
    for iy in range(n):
        for ix in range(n):
            nodes=np.array([((2*iy+j)%ng)*ng+(2*ix+i)%ng for j in range(3) for i in range(3)])
            if material((ix+.5)*h,(iy+.5)*h,gm):matcells.append(nodes);used.update(nodes)
            else:void.update(nodes)
    free=np.array(sorted(used-void));lookup=-np.ones(ng*ng,int);lookup[free]=np.arange(len(free))
    m=np.array([[4,2,-1],[2,16,2],[-1,2,4]])/15.
    d=np.array([[7,-8,1],[-8,16,-8],[1,-8,7]])/6.
    kl=np.kron(d,m)+np.kron(m,d);ml=(h*h/4)*np.kron(m,m)
    rows=[];cols=[];ks=[];ms=[]
    for nodes in matcells:
        loc=lookup[nodes];mask=loc>=0;l=loc[mask]
        rows.extend(np.repeat(l,len(l)));cols.extend(np.tile(l,len(l)))
        ks.extend(kl[np.ix_(mask,mask)].ravel());ms.extend(ml[np.ix_(mask,mask)].ravel())
    K=coo_matrix((ks,(rows,cols)),shape=(len(free),len(free))).tocsr()
    M=coo_matrix((ms,(rows,cols)),shape=(len(free),len(free))).tocsr()
    ev=np.sort(eigsh(K,k=k,M=M,sigma=0,which='LM',return_eigenvectors=False,tol=1e-10))
    return {'n':n,'dofs':len(free),'area':len(matcells)*h*h,'eigenvalues':ev.tolist()}

if __name__=='__main__':
    output={};rng=np.random.default_rng(222)
    errors=[]
    for _ in range(20):
        a=rng.uniform(.1,1.);r=int(rng.integers(1,8));k=rng.uniform(-50,50);c=rng.uniform(-1,1)
        val=sine_fourier([k],a,[r],c)[0,0]
        fun=lambda x:np.sqrt(2/a)*np.sin(r*np.pi*(x-c+a/2)/a)*np.exp(-1j*k*x)
        direct=quad(lambda x:fun(x).real,c-a/2,c+a/2,epsabs=1e-12)[0]+1j*quad(lambda x:fun(x).imag,c-a/2,c+a/2,epsabs=1e-12)[0]
        errors.append(abs(val-direct))
    output['sine_fourier_max_abs_error']=float(max(errors))
    # Exact 1D gluing count across the full strip width.
    fails=[]
    for E in np.linspace(3.017,250.017,150):
        for q in [.173,.883,2.51]:
            w=.8;a=.73;l=2-a;J=12;r=np.arange(1,J+1);rho=(np.pi*r/w)**2
            da=dt_diag(rho,E,a);oa=dt_off(rho,E,a);dl=dt_diag(rho,E,l);ol=dt_off(rho,E,l)
            neg=0
            for ii in range(J):
                z=oa[ii]+np.exp(1j*q)*ol[ii]
                neg+=int(da[ii]+dl[ii]-abs(z)<0)+int(da[ii]+dl[ii]+abs(z)<0)
            sep=rectangle_count(a,w,E)+rectangle_count(l,w,E)
            nmax=int(np.sqrt(E)/np.pi)+2
            exact=sum((np.pi*n+q/2)**2+(np.pi*j/w)**2<E for n in range(-nmax,nmax+1) for j in range(1,J+1))
            if sep+neg!=exact:fails.append((float(E),q,sep+neg,int(exact)))
    output['straight_strip_tests']=450;output['straight_strip_failures']=fails
    gm=Brick(1.5,.75,1.,.5,.25)
    # Independent double-Cauchy adjacent-block expression.
    E=70.13;J=5;N=512;s=setup(gm,J,N,E+1);Q=core_dtn(gm,J,s,E)
    kx,ky=s['kx'],s['ky'];X=-2/np.sqrt(gm.a*gm.b)*kx[:,None]*ky[None,:]/(kx[:,None]**2+ky[None,:]**2-E)
    double=s['Ch'].T@X@s['Cv'];single=Q[2*J:4*J,:J]
    output['adjacent_cross_double_series_abs_error']=float(np.max(abs(double-single)))
    energies=[10.017,20.017,40.017,70.13,100.017,150.017,200.017,250.017]
    output['brick_DtN_counts']=[]
    for E in energies:
        counts,gap=primitive_counts(gm,E,10,1024,[[0,0],[0,np.pi]])
        output['brick_DtN_counts'].append({'E':E,'primitive_counts':counts,'supercell_count':sum(counts),'min_abs_matrix_eigenvalue':gap})
    output['Q2_controls']=[]
    for n in [16,32,64]:
        res=q2_spectrum(gm,n);res['counts']=[int(np.sum(np.array(res['eigenvalues'])<E)) for E in energies]
        output['Q2_controls'].append(res)
        print('Q2',n,'dofs',res['dofs'],'counts',res['counts'],flush=True)
    with open('validation.json','w') as f:json.dump(output,f,indent=2)
    print(json.dumps({k:v for k,v in output.items() if k!='Q2_controls'},indent=2))
