"""Inline ground-mode trial diagnostic with its calculation unchanged.

No eigensolver. Still unvalidated quadrature, not a rigorous lower enclosure.
"""
import math
modes=[(1,1),(1,2),(2,1),(2,2),(1,3),(3,1)];E=10*math.pi**2;m=6
for n in [24,36]:
 gs=[];Q=0
 for i in range(n):
  for j in range(n):
   x=(i+.5)/n;y=(j+.5)/n;rho=rx=ry=0
   for p,q in modes:
    u=2*math.sin(math.pi*p*x)*math.sin(math.pi*q*y)
    ux=2*math.pi*p*math.cos(math.pi*p*x)*math.sin(math.pi*q*y);uy=2*math.pi*q*math.sin(math.pi*p*x)*math.cos(math.pi*q*y)
    rho+=u*u;rx+=u*ux;ry+=u*uy
   gs.append(math.sqrt(rho)*2*math.sin(math.pi*x)*math.sin(math.pi*y));Q+=(rx*rx+ry*ry)/rho/n**2
 R=math.sqrt(E-Q/m);scale=R*R/(2*math.pi*n**4);tab={}
 for dx in range(n):
  for dy in range(n):
   z2=R*R*(dx*dx+dy*dy)/(4*n*n);term=ans=.5
   for k in range(1,100):
    term*=-z2/(k*(k+1));ans+=term
    if abs(term)<1e-16:break
   tab[dx,dy]=scale*ans
 ray=sum(gs[i]*sum(gs[j]*tab[abs(i//n-j//n),abs(i%n-j%n)] for j in range(n*n)) for i in range(n*n))
 print({'m':6,'n':n,'test':'u11','rayleigh':ray,'ratio':ray/(E/(4*math.pi))},flush=True)
