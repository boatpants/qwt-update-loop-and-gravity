"""
Load-determined ticks: duration T and reach R both set by load (empty web: T = R = 1, the Planck tick).
Static isotropic web: alpha = 1/T (clock), psi^2 = 1/R (ruler), coordinate light speed alpha/psi^2 = R/T.
Two candidate rules for the tick's shape:
  A  exact Schwarzschild (P5):  T = (1+L/2)/(1-L/2),  R = 1/(1+L/2)^2
  B  fixed tick size, each source rescaling the tick multiplicatively:  T = e^L,  R = e^-L  (T R = 1)
"""
import sympy as sp, numpy as np
from scipy.optimize import brentq, minimize_scalar
from scipy.integrate import quad
L, al = sp.symbols('Lambda alpha', positive=True)
x = L/2
TA, RA = (1+x)/(1-x), 1/(1+x)**2
TB, RB = sp.exp(L), sp.exp(-L)

print("1. Tick size T*R")
print("   A:", sp.simplify(TA*RA), "  -> 1 at first order, infinite at the horizon (L = 2)")
print("   B:", sp.simplify(TB*RB))
print("\n2. A rewritten in tick terms: is R = ((1 + 1/T)/2)^2 exact?",
      sp.simplify(RA - ((1+1/TA)/2)**2) == 0)
print("   i.e. a tick's reach scale sqrt(R) is the mean of the local rate 1/T and the empty-web rate 1;")
print("   this is P5's balance psi + alpha*psi = 2 written as psi (1 + alpha) = 2.")
print("   At the horizon: rate 1/T = 0, reach R =", sp.limit(RA, L, 2))

print("\n3. PPN (U = L): g_tt = -1 + 2U - 2 beta U^2, g_ij = 1 + 2 gamma U")
for name, T, R in [("A", TA, RA), ("B", TB, RB)]:
    gtt = sp.series(-(1/T)**2, L, 0, 3).removeO()
    gij = sp.series((1/R)**2, L, 0, 2).removeO()
    print(f"   {name}: beta = {sp.nsimplify(-gtt.coeff(L,2)/2)}, gamma = {sp.nsimplify(gij.coeff(L,1)/2)}")
print("   light index n = T/R:  A", sp.series(TA/RA, L, 0, 3).removeO(), "   B", sp.series(TB/RB, L, 0, 3).removeO())

M = 1.0
def areal(T_, R_, rho): return rho/R_(M/rho)
nA = lambda rho: (1+M/(2*rho))**3/(1-M/(2*rho)); nB = lambda rho: np.exp(2*M/rho)
print("\n4. Strong field (G = c = 1, mass M = 1, rho = isotropic radius)")
bA = minimize_scalar(lambda r: nA(r)*r, bounds=(0.6, 10), method='bounded'); bB = minimize_scalar(lambda r: nB(r)*r, bounds=(0.2, 10), method='bounded')
print(f"   shadow radius b:  A {bA.fun:.4f} (3 sqrt3 = {3*np.sqrt(3):.4f})   B {bB.fun:.4f} (2e = {2*np.e:.4f})   delta_B = {bB.fun/bA.fun-1:+.4f}")
print("   EHT Sgr A*: delta = -0.08 +/- 0.09 (VLTI), -0.04 +/- 0.10 (Keck)")
rA = lambda rho: rho*(1+M/(2*rho))**2; rB = lambda rho: rho*np.exp(M/rho)
print(f"   photon sphere, areal radius:  A {rA(bA.x):.4f}   B {rB(bB.x):.4f}")
thr = minimize_scalar(rB, bounds=(0.2, 5), method='bounded')
print(f"   horizon:  A at rho = 0.5 (areal 2M)   B none (rate e^-L > 0 for all finite L)")
print(f"   B areal radius has a minimum (a throat) at rho = {thr.x:.3f}, areal {thr.fun:.4f} = e M: inside it, areal radius grows again")
for comp in [0.1, 0.2, 0.3]:     # neutron-star surface, compactness M / areal radius
    R_areal = M/comp
    ra = brentq(lambda r: rA(r)-R_areal, 0.5, 100); rb = brentq(lambda r: rB(r)-R_areal, thr.x, 100)
    za = 1/((1-M/(2*ra))/(1+M/(2*ra)))-1; zb = np.exp(M/rb)-1
    print(f"   surface redshift at compactness {comp}:  A {za:.4f}   B {zb:.4f}   difference {zb/za-1:+.3%}")

print("\n5. Solar light bending (n = 1 + 2U + c2 U^2): first order equal, second order differs")
G_, Ms, c_, Rs = 6.67430e-11, 1.98892e30, 2.99792458e8, 6.957e8; m = G_*Ms/c_**2
def bend(n):
    lnn = lambda r: np.log(n(m/r))
    d = lambda r: (lnn(r*(1+1e-5))-lnn(r*(1-1e-5)))/(2e-5*r)
    return -2*quad(lambda u: d(Rs*np.cosh(u))*Rs, 0, 40, limit=400)[0]*206264.806e6
a = bend(lambda U: (1+U/2)**3/(1-U/2)); b_ = bend(lambda U: np.exp(2*U))
print(f"   A {a:.3f} uas   B {b_:.3f} uas   difference {b_-a:+.3f} micro-arcsec (straight-path estimate)")
