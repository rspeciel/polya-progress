"""Initial inline diagnostic preserved with the calculation unchanged.

Floating midpoint quadrature and unvalidated Bessel series; NOT a certificate.
Prints results only. Observed output is in square_operator_output.json.
"""
import math,time

def j1_over_z(z):
    term=0.5; ans=term; h=z*z/4
    for k in range(1,100):
        term *= -h/(k*(k+1)); ans+=term
        if abs(term)<1e-16: break
    return ans
n=24; xy=[((i+.5)/n,(j+.5)/n) for i in range(n) for j in range(n)]
for m in [3,4,6,10]:
 modes=sorted([(p*p+q*q,p,q) for p in range(1,12) for q in range(1,12)])[:m]
 E=modes[-1][0]*math.pi**2; ph=[]; Q=0
 for x,y in xy:
  rho=rx=ry=0
  for _,p,q in modes:
   u=2*math.sin(math.pi*p*x)*math.sin(math.pi*q*y)
   ux=2*math.pi*p*math.cos(math.pi*p*x)*math.sin(math.pi*q*y)
   uy=2*math.pi*q*math.sin(math.pi*p*x)*math.cos(math.pi*q*y)
   rho+=u*u; rx+=u*ux; ry+=u*uy
  ph.append(math.sqrt(rho));Q+=(rx*rx+ry*ry)/rho/n**2
 T=m*E-Q;R=math.sqrt(T/m);scale=R**2/(2*math.pi*n**2)
 dif={(dx,dy):scale*j1_over_z(R*math.hypot(dx,dy)/n) for dx in range(n) for dy in range(n)}
 mat=[[ph[i]*ph[j]*dif[abs(i//n-j//n),abs(i%n-j%n)] for j in range(n*n)] for i in range(n*n)]
 v=[p/math.sqrt(m*n*n) for p in ph]; ev=0
 for it in range(50):
  w=[sum(a*b for a,b in zip(row,v)) for row in mat]; nv=math.sqrt(sum(a*a for a in w));new_ev=sum(a*b for a,b in zip(w,v));v=[a/nv for a in w]
  if abs(new_ev-ev)<1e-12: break
  ev=new_ev
 print({'m':m,'n':n,'Q':Q,'largest_K':ev,'E_4pi':E/(4*math.pi),'ratio':ev/(E/(4*math.pi))},flush=True)
