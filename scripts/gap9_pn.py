"""
GAP 9: what must a delayed relation carry?  Units G = c = 1, total mass M = 1, equal masses (eta = 1/4).
Relative motion of two bodies with the relation's content split into:
  Newton:   positions only (instantaneous strength)
  1PN:      + both particles' rates of change (velocities), time-symmetric -> conservative
  2.5PN:    + the time-ASYMMETRIC part left by the light-speed delay -> energy leaves as waves
Relative acceleration (harmonic gauge; Kidder 1995 form):  a = -(M/r^2)[(1+A) n + B v]
  A1 = -(3/2) eta rdot^2 + (1+3eta) v^2 - 2(2+eta) M/r          B1 = -2(2-eta) rdot
  A25 = -(8/5) eta (M/r) rdot (18 v^2 + (2/3) M/r - 25 rdot^2)   B25 = (8/5) eta (M/r)(6 v^2 - 2 M/r - 15 rdot^2)
Checks: (1) 1PN periastron advance = 6 pi M / (a(1-e^2)) per orbit; (2) 2.5PN inspiral = Peters (1964).
"""
import numpy as np
from scipy.integrate import solve_ivp
M=1.0; eta=0.25
def rhs(t,y,pn1,pn25):
    x=y[:2]; v=y[2:]; r=np.linalg.norm(x); n=x/r; rd=n@v; v2=v@v
    A=0;B=0
    if pn1: A+=-1.5*eta*rd**2+(1+3*eta)*v2-2*(2+eta)*M/r; B+=-2*(2-eta)*rd
    if pn25:
        A+=-(8/5)*eta*(M/r)*rd*(18*v2+(2/3)*M/r-25*rd**2)
        B+=(8/5)*eta*(M/r)*(6*v2-2*M/r-15*rd**2)
    a=-(M/r**2)*((1+A)*n+B*v)
    return np.concatenate([v,a])
print("1. Periastron advance (orbit a=200 M, e=0.3), relations carrying positions + velocities (1PN)")
a0,e=200.0,0.3; rp=a0*(1-e); vp=np.sqrt(M*(1+e)/(a0*(1-e)))
sol=solve_ivp(rhs,[0,12*2*np.pi*a0**1.5],[rp,0,0,vp],args=(True,False),rtol=1e-11,atol=1e-11,dense_output=True,max_step=50)
t=np.linspace(0,sol.t[-1],400000); X=sol.sol(t); r=np.hypot(X[0],X[1]); ang=np.unwrap(np.arctan2(X[1],X[0]))
idx=[i for i in range(1,len(r)-1) if r[i]<r[i-1] and r[i]<r[i+1]]
adv=np.diff(ang[idx])-2*np.pi
rmin,rmax=r.min(),r.max(); am=(rmin+rmax)/2; em=(rmax-rmin)/(rmax+rmin)
print(f"   measured advance per orbit: {adv.mean():.5f} rad   GR formula 6 pi M/(a(1-e^2)) with the orbit's measured a, e: {6*np.pi*M/(am*(1-em**2)):.5f} rad")
print("   (positions only, Newton: 0 advance; Mercury's 43\"/century is this same term)")
print("\n2. Inspiral of a circular binary from a = 50 M (same setup as the earlier delay runs: v = 0.14c)")
a0=50.0; v0=a0*np.sqrt(M/a0**3*(1-(3-eta)*M/a0)); T=175000.0   # 1PN circular speed
for label,pn1,pn25 in [("positions + velocities (1PN), no asymmetric part",True,False),("+ time-asymmetric part (2.5PN)",True,True)]:
    s=solve_ivp(rhs,[0,T],[a0,0,0,v0],args=(pn1,pn25),rtol=1e-10,atol=1e-10,dense_output=True,max_step=20)
    ts=np.linspace(0,T,8)
    def avg_r(tt):   # average over one orbit to remove wobble
        w=np.linspace(max(0,tt-2*np.pi*a0**1.5),tt,200) if tt>0 else np.array([0.0]); return np.mean([np.hypot(*s.sol(q)[:2]) for q in w])
    rs=[avg_r(tt) for tt in ts]
    print(f"   {label:48s}: " + " ".join(f"{x/a0:.3f}" for x in rs))
tc=(5/256)*a0**4/(eta*M**3)
print(f"   {'Peters (1964) gravitational-wave inspiral':48s}: " + " ".join(f"{(1-tt/tc)**0.25:.3f}" for tt in np.linspace(0,T,8)))
print("   (separation / starting separation, at 8 evenly spaced times; earlier delay runs gave 1.287 [velocity only] and 0.539 [+acceleration] at the end)")
