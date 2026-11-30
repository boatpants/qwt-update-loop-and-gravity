"""
GAP 2 (light half): do the static hop rule and the river's light speeds describe the same light?
River (flat web flowing inward at v): one-way light speeds c - v (out), c + v (in), sqrt(c^2 - v^2) (across).
Only ROUND-TRIP speeds are measurable without a clock-sync convention.
"""
import sympy as sp, numpy as np, mpmath as mp
v=sp.symbols('v',positive=True)
print("1. Round-trip speeds in the river")
radial = 2/(1/(1-v)+1/(1+v))
print("   radial round trip  =", sp.simplify(radial), "= alpha^2   (alpha^2 = 1 - v^2)")
print("   across the flow    = sqrt(1-v^2) = alpha")
print("   (same arithmetic as Michelson-Morley: along a wind gamma^2, across gamma)")

print("\n2. Light bending by the Sun, exact photon orbit in the river geometry")
mp.mp.dps=30
GM=mp.mpf('1476.625'); R=mp.mpf('6.957e8')
r0=R   # closest approach
b=r0/mp.sqrt(1-2*GM/r0)
f=lambda u: 1/mp.sqrt(abs(1/b**2-(1-2*GM*u)*u**2))   # u = 1/r
# substitute u = u0*(1-s^2) to remove endpoint singularity
u0=1/r0
g=lambda s: f(u0*(1-s**2))*2*u0*s
dphi=2*mp.quad(g,[0,1])-mp.pi
print(f"   river (exact):            {float(dphi*206264.806):.4f} arcsec")
print(f"   static alpha^2 hop rule:  1.7520 arcsec (computed earlier)")

print("\n3. Shapiro radar delay, Earth -> grazing Sun -> Mars and back")
AU=mp.mpf('1.495978707e11'); rE=AU; rM=mp.mpf('1.524')*AU
c=mp.mpf('2.99792458e8')
def delay(speed):   # extra round-trip time vs flat space, straight path, speed(r) = coordinate light speed
    seg=lambda L: mp.quad(lambda z: 1/speed(mp.sqrt(R**2+z**2))-1,[0,L])
    return 2*(seg(mp.sqrt(rE**2-R**2))+seg(mp.sqrt(rM**2-R**2)))/c
alpha2=lambda r: 1-2*GM/r
# river: radial round-trip speed alpha^2, transverse alpha; along a straight grazing path the
# direction changes, so use the exact isotropic (flat-rho) form of the same geometry:
psi=lambda r: 1+GM/(2*r); al=lambda r:(1-GM/(2*r))/(1+GM/(2*r))
riv=lambda r: al(r)/psi(r)**2
print(f"   river geometry:        {float(delay(riv))*1e6:.2f} microseconds")
print(f"   static alpha^2 rule:   {float(delay(alpha2))*1e6:.2f} microseconds")
print("   (Shapiro measured ~200-250 us for Mars; Cassini fixed gamma = 1 to 2e-5)")

print("\n4. Quantum walk on a flowing web: measured light speeds")
import scipy.sparse as sps
from scipy.sparse.linalg import expm_multiply
N=4000; h=0.25; x=np.arange(N)*h+50.0; rs=50.0
vf=np.sqrt(rs/x)                                  # inflow speed (escape speed)
Dp=(sps.diags(np.ones(N-1),1)-sps.diags(np.ones(N-1),-1))/(2j*h)
V=sps.diags(vf); sx=sps.csr_matrix([[0,1],[1,0]])
H=(sps.kron(Dp,sx) - sps.kron(0.5*(V@Dp+Dp@V),sps.eye(2))).tocsc()   # walk + inward flow
X=sps.kron(sps.diags(x),sps.eye(2)).tocsc()
for x0 in [200.0, 450.0]:
    out=[]
    for spin in ([1,1],[1,-1]):                  # outward / inward movers
        g=np.exp(-(x-x0)**2/(4*3.0**2)); psi=np.kron(g,np.array(spin)).astype(complex); psi/=np.linalg.norm(psi)
        s=expm_multiply(-1j*H*10.0,psi)
        out.append((np.real(np.vdot(s,X@s))-x0)/10.0)
    vv=np.sqrt(rs/x0)
    rt=2/(1/out[0]+1/abs(out[1]))
    print(f"   x={x0:.0f}: flow {vv:.3f} | out {out[0]:+.3f} (pred {1-vv:+.3f}) | in {out[1]:+.3f} (pred {-(1+vv):+.3f}) | round trip {rt:.3f} vs alpha^2 {1-vv**2:.3f}")
