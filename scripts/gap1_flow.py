"""
GAP 1: why does the web flow inward at v = sqrt(2GM/r)?
Hypothesis (budget conservation): as a node moves between regions of different load, its total
update budget is conserved:  E = alpha * gamma = constant,  gamma = 1/sqrt(1 - v_local^2/c^2).
Load takes from the internal share; motion makes it up. A node starting at rest far away (alpha=1, gamma=1)
has E = 1, so gamma = 1/alpha  ->  v_local^2/c^2 = 1 - alpha^2.

Checks:
 A. symbolic: with alpha^2 = 1 - 2GM/rc^2 this gives v_local = sqrt(2GM/r) exactly, and E = alpha*gamma
    is GR's conserved energy -> radial free fall matches GR exactly (dr/dtau)
 B. the river flow (Painleve-Gullstrand) IS the set of nodes that obey this with E = 1
 C. the quantum walk from the earlier sim conserves E = alpha*gamma on its own (no rule added)
"""
import sympy as sp, numpy as np
r,M,tau=sp.symbols('r M tau',positive=True)
alpha=sp.sqrt(1-2*M/r)

print("A. Budget conservation -> free-fall speed")
v_loc=sp.sqrt(1-alpha**2)
print("   v_local^2 = 1 - alpha^2 =", sp.simplify(v_loc**2), " (escape speed^2 = 2M/r)")
# GR radial geodesic with Killing energy E: (dr/dtau)^2 = E^2 - alpha^2   (Schwarzschild r, unit mass)
E=sp.symbols('E',positive=True)
drdtau2 = E**2 - alpha**2
# local speed measured by static observer: v_loc^2 = 1 - alpha^2/E^2  (gamma = E/alpha)
gamma = E/alpha
print("   GR: (dr/dtau)^2 with E=1 :", sp.simplify(drdtau2.subs(E,1)), "-> dr/dtau = -sqrt(2M/r)")
print("   GR energy E equals alpha*gamma:", sp.simplify(alpha*gamma - E)==0)

print("\nB. River flow = nodes with E = 1")
# PG time T = proper time of these nodes; their dr/dT:
print("   flow speed in river model: sqrt(2M/r); E=1 node dr/dtau:", sp.sqrt(sp.simplify(drdtau2.subs(E,1))))

print("\nC. Quantum walk conserves alpha*gamma by itself")
import scipy.sparse as sps
from scipy.sparse.linalg import expm_multiply
N,m,rs=4000,1.0,50.0
OFF=52.0
x=np.arange(N)*0.5+OFF; a=np.sqrt(1-rs/x)
sx=sps.csr_matrix([[0,1],[1,0]]); sz=sps.csr_matrix([[1,0],[0,-1]])
Dp=(sps.diags(np.ones(N-1),1)-sps.diags(np.ones(N-1),-1))/(2j*0.5)
A=sps.diags(a); H=(sps.kron(0.5*(A@Dp+Dp@A),sx)+sps.kron(A*m,sz)).tocsc()
x0=400; sig=30
g=np.exp(-(x-x0)**2/(4*sig**2)); psi=np.kron(g,np.array([1,0])).astype(complex); psi/=np.linalg.norm(psi)
X=sps.kron(sps.diags(x),sps.eye(2)).tocsc()
ts=np.linspace(0,1600,17)
st=expm_multiply(-1j*H,psi,start=0,stop=1600,num=17,endpoint=True)
xs=np.array([np.real(np.vdot(s,X@s)) for s in st])
a0=np.sqrt(1-rs/x0)
print("   t      x       v_coord(sim)  v_coord(predicted from E = alpha*gamma)")
for i in range(1,16):
    v=(xs[i-1]-xs[i+1])/(ts[i+1]-ts[i-1])
    ax=np.sqrt(1-rs/xs[i])
    vloc=np.sqrt(max(0,1-(ax/a0)**2))       # E = a0 (released at rest at x0)
    print(f"   {ts[i]:<6.0f} {xs[i]:7.2f}  {v:.5f}       {ax*vloc:.5f}")
X2=sps.kron(sps.diags(x**2),sps.eye(2)).tocsc()
print("\n   packet width vs distance over which alpha changes by 10%")
for i in [4,8,12,14,15]:
    s=st[i]; w=np.sqrt(np.real(np.vdot(s,X2@s))-xs[i]**2)
    xi=xs[i]; ax=np.sqrt(1-rs/xi); dadx=rs/(2*xi**2*ax)
    print(f"   t={ts[i]:<5.0f} x={xi:6.1f}  width={w:5.1f}  alpha-scale={0.1*ax/dadx:6.1f}")
