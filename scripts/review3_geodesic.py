"""GR radial free fall from rest in isotropic coordinates (A=alpha^2, B=psi^4), coordinate drop vs t,
compared with the classical limits of the old and new walker Hamiltonians."""
import numpy as np
from scipy.integrate import solve_ivp
GM=25.0
def shares(r):
    L=GM/r; a=(1-L/2)/(1+L/2); p=1+L/2; return a,p
def d(f,r,h=1e-4): return (f(r+h)-f(r-h))/(2*h)
A=lambda r: shares(r)[0]**2; B=lambda r: shares(r)[1]**4
def gr(t,y):
    r,v=y; return [v, -d(A,r)/(2*B(r)) + (d(A,r)/A(r)-d(B,r)/(2*B(r)))*v*v]
def ham(F):  # classical H = sqrt(alpha^2 m^2 + F^2 p^2), m=1
    def f(t,y):
        r,p=y; a=shares(r)[0]; Fr=F(r); H=np.sqrt(a*a+Fr*Fr*p*p)
        return [Fr*Fr*p/H, -(a*d(lambda s: shares(s)[0],r)+Fr*d(F,r)*p*p)/H]
    return f
Fold=lambda r: shares(r)[0]; Fnew=lambda r: shares(r)[0]/shares(r)[1]**2
ts=np.linspace(0,600,7)
g=solve_ivp(gr,(0,600),[800,0],t_eval=ts,rtol=1e-11,atol=1e-12)
o=solve_ivp(ham(Fold),(0,600),[800,0],t_eval=ts,rtol=1e-11,atol=1e-12)
n=solve_ivp(ham(Fnew),(0,600),[800,0],t_eval=ts,rtol=1e-11,atol=1e-12)
print("   t     GR geodesic  new H (classical)  old H (classical)  Newton")
for i,t in enumerate(ts):
    print(f"   {t:<5.0f} {800-g.y[0][i]:9.4f}    {800-n.y[0][i]:9.4f}          {800-o.y[0][i]:9.4f}         {0.5*GM/800**2*t*t:8.4f}")
