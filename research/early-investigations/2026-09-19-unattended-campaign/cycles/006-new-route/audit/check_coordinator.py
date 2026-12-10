from fractions import Fraction as F
import json
from pathlib import Path

def matrix(n): return [[F(0) for _ in range(n)] for _ in range(n)]
def assemble(step):
    coords=[(x,y) for y in range(step,4,step) for x in range(step,4,step)]
    lookup={v:i for i,v in enumerate(coords)}
    K=matrix(len(coords)); M=matrix(len(coords)); area=F(0)
    for x in range(0,4,step):
      for y in range(0,4,step):
        triangles=[[(x,y),(x+step,y),(x+step,y+step)],[(x,y),(x+step,y+step),(x,y+step)]]
        for vs in triangles:
          det=(vs[1][0]-vs[0][0])*(vs[2][1]-vs[0][1])-(vs[2][0]-vs[0][0])*(vs[1][1]-vs[0][1])
          ar=F(abs(det),2);area+=ar
          grad=[(F(vs[(i+1)%3][1]-vs[(i+2)%3][1],det),F(vs[(i+2)%3][0]-vs[(i+1)%3][0],det)) for i in range(3)]
          for i,u in enumerate(vs):
            if u not in lookup: continue
            for j,v in enumerate(vs):
              if v not in lookup: continue
              ii=lookup[u];jj=lookup[v]
              K[ii][jj]+=ar*(grad[i][0]*grad[j][0]+grad[i][1]*grad[j][1])
              M[ii][jj]+=ar*F(2 if i==j else 1,12)
    return coords,K,M,area

def ldl(A):
    n=len(A); L=matrix(n); D=[]
    for i in range(n):
      d=A[i][i]-sum(L[i][j]**2*D[j] for j in range(i));assert d
      D.append(d);L[i][i]=1
      for r in range(i+1,n):L[r][i]=(A[r][i]-sum(L[r][j]*L[i][j]*D[j] for j in range(i)))/d
    assert all(A[i][j]==sum(L[i][k]*D[k]*L[j][k] for k in range(n)) for i in range(n) for j in range(n))
    return D

coords,K,M,area=assemble(1); c=coords.index((2,2)); e=F(7,4)
B=[[K[i][j]-e*M[i][j] for j in range(9)] for i in range(9)]
order=[i for i in range(9) if i!=c]+[c]
D=ldl([[B[i][j] for j in order] for i in order])
assert all(x>0 for x in D[:-1]) and D[-1]<0
cc,Kc,Mc,Ac=assemble(2)
assert area==Ac==16 and Kc==[[4]] and Mc==[[2]]
assert sum(map(sum,K))==12 and sum(map(sum,M))==F(43,6)
assert sum(map(sum,B))==F(-13,24)
assert Kc[0][0]-e*Mc[0][0]==F(1,2)
KB=[[192,-48,-96,0],[-48,192,0,-96],[-96,0,192,-48],[0,-96,-48,192]]
MB=[[24,4,8,4],[4,24,4,8],[8,4,24,4],[4,8,4,24]]
BB=[[F(KB[i][j],48)-F(5,4)*F(MB[i][j],48) for j in range(4)] for i in range(4)]
BD=ldl([[BB[i][j] for j in [1,2,3,0]] for i in [1,2,3,0]])
assert all(x>0 for x in BD[:-1]) and BD[-1]<0
vectors=[[1,1,1,1],[1,-1,1,-1],[1,1,-1,-1],[1,-1,-1,1]]
bands=[];signed=[]
for v in vectors:
 kv=sum(KB[0][j]*v[j] for j in range(4));mv=sum(MB[0][j]*v[j] for j in range(4))
 assert all(sum(KB[i][j]*v[j] for j in range(4))==kv*v[i] for i in range(4))
 assert all(sum(MB[i][j]*v[j] for j in range(4))==mv*v[i] for i in range(4))
 bands.append(F(kv,mv));signed.append(F(kv,48)-F(5,4)*F(mv,48))
assert bands==[F(6,5),6,15,21]
assert signed==[F(-1,24),F(19,8),F(55,12),F(79,12)]
out={"status":"Exact rational finite-element algebra; not a proof of Polya or a new full proof audit.","assembly":"Independent cellwise affine-gradient and simplex mass integrals; no imported assembled stencil.","vertices":coords,"area":area,"K":K,"M":M,"e":e,"center_last_order":[coords[i] for i in order],"LDL_pivots":D,"schur":D[-1],"coarse_K":Kc,"coarse_M":Mc,"coarse_pencil":F(1,2),"fine_inertia":{"negative":1,"zero":0,"positive":8},"bloch_gauged_K_times48":KB,"bloch_gauged_M_times48":MB,"bloch_generalized_bands":bands,"bloch_pencil_eigenvalues":signed,"bloch_elimination_pivots":BD,"limits":"Bloch gauge interpretation and universal implications require analytic verification; matrix identities checked exactly."}
Path(__file__).with_name('coordinator_exact.json').write_text(json.dumps(out,default=str,indent=2)+"\n")
print(json.dumps({"finite_schur":str(D[-1]),"eliminated_pivots":[str(x) for x in D[:-1]],"bloch_schur":str(BD[-1]),"coarse_pencil":"1/2"},indent=2))
