# Diagnostic grid evaluation of I(E) for the equilateral codimension-one example
# (sites: equilateral triangle of side 2; V = (1,1,1)^perp; m = 2), via the inverse-form identity
# I(E) = #{j : |z-a_j|^2 < E} - 1[ sum_j w_j/(|z-a_j|^2-E) < 0 ],  w_j = 1/3.
import numpy as np
d = 2.0; a = d/np.sqrt(3)*np.exp(2j*np.pi*np.arange(3)/3); w = np.ones(3)/3
def I(E, h=0.003):
    R = np.sqrt(E); tot_in = 0; lost = 0
    for x in np.arange(a.real.min()-R+h/2, a.real.max()+R, h):
        z = x+1j*np.arange(a.imag.min()-R+h/2, a.imag.max()+R, h); q = np.abs(z[:,None]-a[None,:])**2 - E
        tot_in += (q < 0).sum(); lost += ((w[None,:]/q).sum(1) < 0).sum()
    return (tot_in - lost)*h*h
for E in [0.8, 1.0, 1.1, 1.2, 1.4, 1.7, 2.0, 3.0, 5.0, 10.0]:
    v = I(E); print(f'E={E:5.2f} I={v:8.4f} 2piE-I={2*np.pi*E-v:.4f} (4pi/3={4*np.pi/3:.4f})')
