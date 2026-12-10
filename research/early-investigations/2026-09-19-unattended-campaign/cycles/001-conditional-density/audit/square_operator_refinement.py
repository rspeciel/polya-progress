"""Inline rank-six refinement preserved with its calculation unchanged.

Floating diagnostic only; output is retained in square_operator_output.json.
"""
import math
m=6;modes=[(1,1),(1,2),(2,1),(2,2),(1,3),(3,1)];E=10*math.pi**2
for n in [24,36]:
 ph=[];Q=0
 for i in range(n):
  for j in range(n):
   x=(i+.5)/n;y=(j+.5)/n;rho=rx=ry=0
   for p,q in modes:
    u=2*math.sin(math.pi*p*x)*math.sin(math.pi*q*y)
    ux=2*math.pi*p*math.cos(math.pi*p*x)*math.sin(math.pi*q*y)
    uy=2*math.pi*q*math.sin(math.pi*p*x)*math.cos(math.pi*q*y)
    rho+=u*u;rx+=u*ux;ry+=u*uy
   ph.append(math.sqrt(rho));Q+=(rx*rx+ry*ry)/rho/n**2
 R=math.sqrt(E-Q/m);scale=R*R/(2*math.pi*n*n);tab={}
 for dx in range(n):
  for dy in range(n):
   z2=R*R*(dx*dx+dy*dy)/(4*n*n);term=ans=.5
   for k in range(1,100):
    term*=-z2/(k*(k+1));ans+=term
    if abs(term)<1e-16:break
   tab[dx,dy]=scale*ans
 v=[a/math.sqrt(m*n*n) for a in ph]
 mat=[[ph[i]*ph[j]*tab[abs(i//n-j//n),abs(i%n-j%n)] for j in range(n*n)] for i in range(n*n)]
 w=[sum(a*b for a,b in zip(row,v)) for row in mat]
 simple=sum(a*b for a,b in zip(w,v));ev=0
 for iteration in range(60):
  w=[sum(a*b for a,b in zip(row,v)) for row in mat];norm=math.sqrt(sum(a*a for a in w));ev_new=sum(a*b for a,b in zip(w,v));v=[a/norm for a in w]
  if abs(ev_new-ev)<1e-11:break
  ev=ev_new
 print({'m':m,'n':n,'Q':Q,'phi_trial':simple,'phi_ratio':simple/(E/(4*math.pi)),'eigen_ratio':ev/(E/(4*math.pi))},flush=True)
