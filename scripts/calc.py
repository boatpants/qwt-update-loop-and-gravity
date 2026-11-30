import numpy as np, sympy as sp

print("=== 1. Budget rule vs exact GR (circular orbit, Schwarzschild) ===")
G,M,r,c=sp.symbols('G M r c',positive=True)
v2=G*M/r                       # orbital speed^2 (coordinate)
vesc2=2*G*M/r
budget=sp.sqrt(1-vesc2/c**2-v2/c**2)
gr=sp.sqrt(1-3*G*M/(r*c**2))   # exact Schwarzschild circular-orbit clock rate
print("budget - GR =",sp.simplify(budget-gr))

print("\n=== 2. GPS benchmark (vs ground clock on rotating Earth) ===")
Gn,Me,cn=6.67430e-11,5.9722e24,2.99792458e8
Re=6.371e6; a=2.6560e7; day=86400
w=7.2921159e-5; vg=w*Re
def rate(r,v): return np.sqrt(1-2*Gn*Me/(r*cn**2)-v**2/cn**2)
vs=np.sqrt(Gn*Me/a)
grav=(np.sqrt(1-2*Gn*Me/(a*cn**2))-np.sqrt(1-2*Gn*Me/(Re*cn**2)))*day*1e6
net=(rate(a,vs)-rate(Re,vg))*day*1e6
print(f"gravity-only gain: {grav:+.1f} us/day   (published ~ +45.7)")
print(f"net with motion:   {net:+.1f} us/day   (published ~ +38.6)")

print("\n=== 3. Photon sphere: where budget rule gives rate = 0 for an orbit ===")
print("solve 1 - 2GM/rc^2 - GM/rc^2 = 0 ->", sp.solve(1-3*G*M/(r*c**2),r), " (GR photon sphere = 3GM/c^2)")

print("\n=== 4. Does SR time dilation EMERGE from a discrete quantum walk? ===")
# split-step walk, coin rotation theta: dispersion cos(w) = cos(theta) cos(k)
theta=0.05
print(" v      walk clock rate   sqrt(1-v^2)   diff")
for k in [0.01,0.03,0.05,0.1,0.2,0.4]:
    om=np.arccos(np.cos(theta)*np.cos(k))
    v=np.cos(theta)*np.sin(k)/np.sin(om)      # group velocity dw/dk
    clock=(om-k*v)/theta                      # phase advance along worldline / rest rate
    print(f"{v:.3f}   {clock:.5f}          {np.sqrt(1-v**2):.5f}       {clock-np.sqrt(1-v**2):+.1e}")
