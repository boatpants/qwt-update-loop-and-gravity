"""
A budget functional for the static web. Shares: u = psi (move factor, u^2 = 1/reach), v = alpha*psi (clock-times-move),
clock share alpha = v/u. A node of mass m couples through its clock share (P7: its rate is m alpha), source term -m v/u.
Candidate energy of the web's relations (one density, bilinear in the two shares):
        E = (1/2 pi) Int grad u . grad v d^3x
 1. Variation: what equations do u and v obey?  One mass: which geometry comes out?
 2. Normalization: does the cross term of two masses give Newton's -m1 m2 / d?
 3. Equal weights: is k = 1/2 forced, and by what?  (exchange-symmetric vs non-symmetric functional)
 4. Rule B = the same functional with the constraint u v = 1 (fixed tick size, T R = 1/(u v)).
 5. Comparison only (not used above): GR's static action density in the same variables.
Units G = c = 1.
"""
import sympy as sp, numpy as np
from scipy.integrate import dblquad
x, y, z, r, M, k, lam = sp.symbols('x y z r M k lambda', real=True)
u, v = sp.Function('u')(x, y, z), sp.Function('v')(x, y, z)
grad = lambda f: [sp.diff(f, c) for c in (x, y, z)]
dot = lambda a, b: sum(ai*bi for ai, bi in zip(a, b))
def EL(L, f):
    return sp.simplify(sp.diff(L, f) - sum(sp.diff(sp.diff(L, sp.diff(f, c)), c) for c in (x, y, z)))

L0 = dot(grad(u), grad(v))/(2*sp.pi)
print("1. Field equations away from nodes:")
print("   vary v:", EL(L0, v), "= 0   -> u harmonic")
print("   vary u:", EL(L0, u), "= 0   -> v harmonic")
# point mass: u = 1 + a/r, v = 1 - b/r; source -M v/u at the node: Gauss on each equation
a, b = sp.symbols('a b')
# vary v:  -(1/2pi) lap u = -M/u  -> flux of u = 2 pi * (-M) ... at linear order lap(a/r) = -4 pi a delta
eq_v = sp.Eq(-M - (1/(2*sp.pi))*(-4*sp.pi*a), 0)   # vary v: -M/u delta - (1/2pi) lap u = 0, lap(a/r) = -4 pi a delta
eq_u = sp.Eq(M - (1/(2*sp.pi))*(4*sp.pi*b), 0)     # vary u: +M v/u^2 delta - (1/2pi) lap v = 0, lap(-b/r) = 4 pi b delta
sol = sp.solve([eq_v, eq_u], [a, b])
print(f"   one mass, linear order at the node: u = 1 + {sol[a]}/r,  v = 1 - {sol[b]}/r")
U = 1 + sol[a]/r; V = 1 - sol[b]/r
print("   clock alpha = v/u =", sp.simplify(V/U), ";  ruler psi^4 = u^4 =", sp.factor(U**4))
print("   -> exactly Schwarzschild in isotropic coordinates (u, v harmonic everywhere outside the node).")

print("\n2. Normalization: interaction energy of two masses from the functional")
def integrand(zz, rho):
    r1 = np.hypot(rho, zz); r2 = np.hypot(rho, zz-1.0)
    g1 = -np.array([rho, zz])/r1**3; g2 = -np.array([rho, zz-1.0])/r2**3
    return np.dot(g1, g2)*2*np.pi*rho
I = sum(dblquad(integrand, rl, rh, zl, zh, epsabs=1e-10, epsrel=1e-8)[0]
        for zl, zh in [(-60, -1), (-1, 0), (0, .5), (.5, 1), (1, 2), (2, 61)] for rl, rh in [(0, .5), (.5, 2), (2, 60)]) + 4*np.pi/60
m1 = m2 = 1.0
E_cross = (1/(2*np.pi))*(m1/2)*(-m2/2)*I + (1/(2*np.pi))*(m2/2)*(-m1/2)*I   # grad u1.grad v2 + grad u2.grad v1
print(f"   E_cross = {E_cross:.4f}   (Newton: -m1 m2/d = -1.0000)")

print("\n3. Is k = 1/2 forced? Add a non-symmetric piece lambda (grad u)^2 and redo the one-mass solution")
L1 = L0 + lam*dot(grad(u), grad(u))
print("   vary v:", EL(L1, v), " ;  vary u:", EL(L1, u))
# matter term -M (v/u) delta. Vary v: -(1/2pi) lap u - (M/u) delta = 0  -> u = 1 + M/(2r)
# vary u: -(1/2pi) lap v - 2 lam lap u + (M v/u^2) delta = 0 -> lap v = 2 pi M delta + 8 pi^2 lam M delta
a2 = M/2; b2 = (2*sp.pi*M + 8*sp.pi**2*lam*M)/(4*sp.pi)
s2 = {sp.Symbol('a2'): a2}
kk = sp.simplify(a2/(a2+b2))
print(f"   u = 1 + {a2}/r, v = 1 - {sp.simplify(b2)}/r  ->  k = a/(a+b) = {kk}, gamma = 2k = {sp.simplify(2*kk)}")
print("   k = 1/2 (gamma = 1) only when the functional treats the two shares alike (lambda = 0).")

print("\n4. Rule B: same functional, constraint u v = 1 (fixed tick size). Write u = e^phi, v = e^-phi:")
phi = sp.Function('phi')(x, y, z)
LB = (L0.subs({u: sp.exp(phi), v: sp.exp(-phi)}).doit())
print("   density =", sp.simplify(LB), " -> vary phi:", EL(sp.simplify(LB), phi), "= 0: phi harmonic")
print("   one mass: phi = M/(2r): alpha = v/u = exp(-M/r), psi^2 = exp(M/r): the exponential metric.")

print("\n5. Comparison only: GR's static Einstein-Hilbert density for ds^2 = -(v/u)^2 dt^2 + u^4 dx^2")
coords = sp.symbols('t x y z')
X = [sp.Symbol('t'), x, y, z]
g = sp.diag(-(v/u)**2, u**4, u**4, u**4)
ginv = g.inv(); n = 4
Gam = [[[sum(ginv[i, l]*(sp.diff(g[l, j], X[kx]) + sp.diff(g[l, kx], X[j]) - sp.diff(g[j, kx], X[l])) for l in range(n))/2
         for kx in range(n)] for j in range(n)] for i in range(n)]
# Gamma-Gamma form of the action (Einstein's), equal to sqrt(-g) R up to a total derivative
LGG = sp.sqrt(-g.det())*sum(ginv[a_, b_]*(Gam[i][j][a_]*Gam[j][i][b_] - Gam[i][a_][b_]*Gam[j][i][j])
                            for a_ in range(n) for b_ in range(n) for i in range(n) for j in range(n))
LGG = sp.simplify(LGG)
ratio = sp.simplify(LGG/dot(grad(u), grad(v)))
print("   Einstein's Gamma-Gamma density / (grad u . grad v) =", ratio)
