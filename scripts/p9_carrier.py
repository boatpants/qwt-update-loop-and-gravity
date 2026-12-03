"""
Deriving the carrier law, and with it P5's coefficient. Units G = c = 1, source mass M = 1, rho = relation
distance in empty-web units (P3). Ruler psi (a tick reaches 1/psi^2), clock alpha (a tick lasts 1/alpha).

Premises used: P1 (a cluster is a node), P3 (relation distance in empty-web units), P4 (linear write),
P9 (influence is carried by the massless walk), and v1.1's ticks. The question: when the walk carries a source's
influence through the web that source loads, what law does the tick-summed influence obey?

PART 1  Two ways to count the same walk.
        (a) In empty-web units. The move stage H = 1/2{F, sigma.p}, F = alpha/psi^2, unitary on empty-web cells.
            H = F^(1/2) (sigma.p) F^(1/2) exactly, so H^2 = -F div(F grad) + spin terms; summed over ticks with a
            static source the scalar part gives  div(F grad S) = source.
        (b) On the web's own cells. Each cell is one tick: reach 1/psi^2, so psi^6 cells per empty-web volume and
            psi^4 cell faces per empty-web area; the walk hops once per tick, pace alpha. Flux per empty-web area
            = (faces psi^4) x (pace alpha) x (difference per cell, grad S / psi^2) = alpha psi^2 grad S, so
            div(alpha psi^2 grad S) = source.  A node reads the influence on its own cell.
        In both, increments counted in local ticks compose multiplicatively: d(1/alpha) = (1/alpha) dS, so
        alpha = exp(-S). (An additive count needs gamma = 3; tick_derive.py Part 5.)
PART 2  Which count gives which beta, for a ruler psi = 1 + k L (P3 + P4: flat-harmonic)?
PART 3  P1 (Nordtvedt eta = 4 beta - gamma - 3 = 0, gamma = 2k; simulated in tick_derive.py Part 3) picks k.
PART 4  Nonlinear check: the clock from count (b) at the k that P1 picks, against Schwarzschild, to all orders.
PART 5  What this makes of P5: count (b) with alpha = exp(-S) is linear in alpha, div(psi^2 grad alpha) = 0;
        with a flat-harmonic ruler this is exactly the two-share energy's field equations.
"""
import numpy as np, sympy as sp
from scipy.integrate import cumulative_trapezoid

# ---------------- PART 1: the exact factorisation of the move stage
x, y, z = sp.symbols('x y z', real=True)
Ff = sp.Function('F')(x, y, z); f = sp.Function('f')(x, y, z)
sx = sp.Matrix([[0, 1], [1, 0]]); sy = sp.Matrix([[0, -sp.I], [sp.I, 0]]); sz = sp.Matrix([[1, 0], [0, -1]])
def sdotp(v):  # sigma.p acting on a 2-spinor (p = -i grad)
    return -sp.I*(sx*v.diff(x) + sy*v.diff(y) + sz*v.diff(z))
v = sp.Matrix([f, sp.Function('g')(x, y, z)])
lhs = (Ff*sdotp(v) + sdotp(Ff*v))/2
rhs = sp.sqrt(Ff)*sdotp(sp.sqrt(Ff)*v)
print("PART 1. Move stage H = 1/2{F, sigma.p} equals F^(1/2)(sigma.p)F^(1/2):",
      "difference =", sp.simplify(lhs - rhs).T)
print("   (a) empty-web count: tick-summed static law div(F grad S) = source, F = alpha/psi^2")
print("   (b) own-cell count:  div(alpha psi^2 grad S) = source  (faces psi^4 x pace alpha x gradient / psi^2)")

# ---------------- PART 2: beta from each count, symbolically to second order
r, M, k, C = sp.symbols('rho M k C', positive=True)
U = M/r
def beta_from(p):
    """Conductivity alpha psi^p with alpha = exp(-S): r^2 alpha psi^p S' = M  ->  alpha' = M/(r^2 psi^p)."""
    psi = 1 + k*U
    dalpha = M/(r**2*psi**p)
    alpha = 1 + sp.integrate(sp.series(dalpha, M, 0, 3).removeO(), (r, sp.oo, r))
    # alpha = 1 - U + (beta - 1/2) U^2  (isotropic gauge, g_tt = -alpha^2 = -(1 - 2U + 2 beta U^2))
    c2 = sp.expand(alpha).coeff(M, 2)*r**2
    return sp.simplify(c2 + sp.Rational(1, 2))
bA, bB = beta_from(-2), beta_from(2)
print("\nPART 2. beta for a ruler psi = 1 + kL (gamma = 2k)")
print(f"   (a) empty-web count: beta = {bA}")
print(f"   (b) own-cell count:  beta = {bB}")

# ---------------- PART 3: P1
print("\nPART 3. P1: a cluster falls like a node, eta = 4 beta - gamma - 3 = 0")
for name, b in [("(a) empty-web count", bA), ("(b) own-cell count", bB)]:
    kr = sp.Symbol('kr', real=True)
    kk = sp.solve(sp.Eq((4*b - 2*k - 3).subs(k, kr), 0), kr)[0]
    print(f"   {name}: eta = {sp.expand(4*b-2*k-3)}  ->  k = {kk}, gamma = {2*kk}, beta = {b.subs(k, kk)}")
print("   Cassini: gamma = 1 +/- 2.3e-5. Only the own-cell count survives, and it forces k = 1/2.")

# ---------------- PART 4: nonlinear, all orders, own-cell count at k = 1/2
rho = np.geomspace(0.51, 4e4, 60000)
def clock(psi, iters=400):
    alpha = np.ones_like(rho)
    for _ in range(iters):
        fS = 1.0/(rho**2*alpha*psi**2)
        S = 1.0/rho[-1] - cumulative_trapezoid(fS[::-1], rho[::-1], initial=0)[::-1]
        new = np.exp(-S)
        if np.max(np.abs(new - alpha)) < 1e-14: break
        alpha = 0.5*alpha + 0.5*new
    return alpha
h = 1/(2*rho)
a = clock(1 + h)
exact = (1 - h)/(1 + h)
print("\nPART 4. Own-cell count, ruler psi = 1 + L/2, clock iterated to its fixed point (nothing about alpha put in)")
for r0 in [0.6, 1.0, 2.0, 10.0]:
    i = np.argmin(abs(rho - r0))
    print(f"   rho = {rho[i]:5.2f} (L = {1/rho[i]:.3f}): alpha = {a[i]:.9f}   Schwarzschild {exact[i]:.9f}")
print(f"   max |difference| over rho > 0.55: {np.max(np.abs(a-exact)[rho > 0.55]):.1e}")

# ---------------- PART 5: equivalence with the two-share energy
u = sp.Function('u')(x, y, z); w = sp.Function('v')(x, y, z)
lap = lambda q: sum(q.diff(s, 2) for s in (x, y, z))
div = lambda vec: sum(vec[i].diff(s) for i, s in enumerate((x, y, z)))
grad = lambda q: [q.diff(s) for s in (x, y, z)]
al = w/u
lhs5 = div([u**2*gi for gi in grad(al)])
print("\nPART 5. With alpha = exp(-S), alpha psi^2 grad S = -psi^2 grad alpha: the carrier law is linear,")
print("   div(psi^2 grad alpha) = 0. Writing u = psi, v = alpha psi:")
print("   div(u^2 grad(v/u)) - (u Lap v - v Lap u) =", sp.simplify(lhs5 - (u*lap(w) - w*lap(u))))
print("   The ruler is flat-harmonic (P3 + P4), so the carrier law holds exactly when v is harmonic too:")
print("   Lap u = 0 and Lap v = 0, the two-share energy's field equations. P5's energy is a consequence.")
