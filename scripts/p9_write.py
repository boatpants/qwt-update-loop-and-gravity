"""
Can the write also be counted in local ticks? p9_carrier.py counts the read (the clock) on the web's own cells and
the write (the ruler) in empty-web units (P3). This script tries every way of counting the write locally.
Units G = c = 1, source mass M, rho = relation distance (empty-web units). Clock alpha = exp(-S) from the
own-cell carrier, div(alpha psi^2 grad S) = -4 pi M delta, in every case.

CASE 0  Write in empty-web units (P3 + P4): psi = 1 + L/2, flat-harmonic.
CASE 1  Write carried like the read, on own cells, multiplicative: psi = exp(S_w / 2).
CASE 2  Write carried like the read, on own cells, additive:       psi = 1 + S_w / 2.
CASE 3  Write with relation distance counted in local ticks: psi = 1 + M / (2 D), D = sum of tick reaches
        from the source, D(rho) = integral_0^rho psi^2.
Test for each: is the static exterior a vacuum solution of the full dynamics? Sec. 7: P1 + the boosted write
self-couple to GR (Deser 1970), so a single mass must give the vacuum Einstein equations, G_mu_nu = 0.
"""
import numpy as np, sympy as sp
from scipy.integrate import solve_ivp

r, M, t, th, ph = sp.symbols('rho M t theta phi', positive=True)

def einstein_static(alpha, psi):
    """G^t_t and G^rho_rho for ds^2 = -alpha^2 dt^2 + psi^4 (d rho^2 + rho^2 dOmega^2)."""
    X = [t, r, th, ph]
    g = sp.diag(-alpha**2, psi**4, psi**4*r**2, psi**4*r**2*sp.sin(th)**2)
    gi = g.inv()
    Gam = [[[sum(gi[a, d]*(g[d, b].diff(X[c]) + g[d, c].diff(X[b]) - g[b, c].diff(X[d])) for d in range(4))/2
              for c in range(4)] for b in range(4)] for a in range(4)]
    def Ric(b, c):
        return sum(Gam[a][b][c].diff(X[a]) - Gam[a][b][a].diff(X[c])
                   + sum(Gam[a][a][d]*Gam[d][b][c] - Gam[a][c][d]*Gam[d][b][a] for d in range(4)) for a in range(4))
    R = [[Ric(b, c) for c in range(4)] for b in range(4)]
    Rs = sum(gi[a, b]*R[a][b] for a in range(4) for b in range(4))
    Gtt = gi[0, 0]*R[0][0] - Rs/2
    Grr = gi[1, 1]*R[1][1] - Rs/2
    return Gtt, Grr

def series_S(relation, order=5):
    """Solve rho^2 alpha psi^2 S' = M (S -> 0) as a series in u = M/rho, with psi = relation(S)."""
    a = sp.symbols(f'a1:{order+1}')
    u = sp.Symbol('u')
    S = sum(a[i]*u**(i+1) for i in range(order))
    psi = relation(S)
    # rho^2 dS/drho = -u^2 dS/du * (rho^2/M) * (M/rho^2) ... with u = M/rho: rho^2 S' = -M dS/du
    expr = sp.series(-sp.diff(S, u)*sp.exp(-S)*psi**2 - (-1), u, 0, order).removeO()
    sol = sp.solve([expr.coeff(u, i) for i in range(order)], a, dict=True)[0]
    return sp.expand(S.subs(sol)), u

print("CASE 0. Write in empty-web units: psi = 1 + M/2rho")
x = M/(2*r)
a0, p0 = (1 - x)/(1 + x), 1 + x
Gtt, Grr = einstein_static(a0, p0)
print("   clock from the carrier = (1 - M/2rho)/(1 + M/2rho) (p9_carrier.py Part 4)")
print("   vacuum Einstein: G^t_t =", sp.simplify(Gtt), "  G^rho_rho =", sp.simplify(Grr))

print("\nCASE 1. Write on own cells, multiplicative: psi = exp(S_w/2), S_w = S (same law, same source)")
print("   then alpha psi^2 = exp(-S) exp(S) = 1, so the carrier is flat: S = M/rho exactly.")
a1, p1 = sp.exp(-M/r), sp.exp(M/(2*r))
Gtt, Grr = einstein_static(a1, p1)
print("   alpha = exp(-L), psi^2 = exp(L): fixed tick size (rule B), the exponential metric.")
print("   G^rho_rho =", sp.simplify(Grr), " (not vacuum; rule B also needs a preferred frame, Sec. 7)")

print("\nCASE 2. Write on own cells, additive: psi = 1 + S/2")
S2, u = series_S(lambda S: 1 + S/2, order=5)
Sgr = sp.series(2*sp.atanh(u/2), u, 0, 6).removeO()      # GR: S = -ln alpha = 2 artanh(M/2rho)
print("   S      =", S2)
print("   GR     =", sp.expand(Sgr))
print("   S - GR =", sp.expand(S2 - Sgr))
psi2 = sp.expand(1 + S2/2)
print("   psi - (1 + M/2rho) =", sp.expand(psi2 - (1 + u/2)))
a2 = sp.exp(-S2.subs(u, M/r)); p2 = psi2.subs(u, M/r)
Gtt, Grr = einstein_static(a2, p2)
lead_t = sp.series(sp.simplify(Gtt*r**2/M**2), M, 0, 4).removeO()
lead_r = sp.series(sp.simplify(Grr*r**2/M**2), M, 0, 4).removeO()
print("   vacuum Einstein, leading terms: G^t_t =", sp.simplify(lead_t*M**2/r**2),
      "  G^rho_rho =", sp.simplify(lead_r*M**2/r**2))
print("   PPN beta, gamma at 1PN:", "gamma = 1 (psi = 1 + U/2 + ...), beta = 1 (alpha to U^2 unchanged)")

print("\nCASE 3. Relation distance counted in local ticks: psi = 1 + M/(2D), D' = psi^2, D(0) = 0")
def solve_case3(core):
    # integrate outward from a tiny rho with the small-rho behaviour D ~ (3 M^2 rho / 4)^(1/3) scaled by core
    r0 = 1e-8
    D0 = core*(3*0.25*r0)**(1/3)
    sol = solve_ivp(lambda rr, D: [(1 + 1/(2*D[0]))**2], [r0, 1e5], [D0], rtol=1e-11, atol=1e-14,
                    dense_output=True, method='LSODA')
    return sol
for core in [1.0]:
    sol = solve_case3(core)
    for rr in [1e2, 1e3, 1e4, 1e5]:
        D = sol.sol(rr)[0]
        dev = (1 + 1/(2*D)) - (1 + 1/(2*rr))
        print(f"   rho = {rr:7.0e}: D - rho = {D-rr:9.4f}   (psi - (1 + M/2rho)) rho^2 = {dev*rr**2:9.4f}"
              f"   ln(rho) = {np.log(rr):6.3f}")
print("   D - rho grows like M ln(rho) (every loaded tick is shorter), so psi = 1 + M/2rho - (M^2/2) ln(rho)/rho^2 + ...")
print("   A log term at second order: not Schwarzschild in any radius, so not vacuum (Birkhoff: every spherical")
print("   vacuum exterior is Schwarzschild, whose isotropic ruler is exactly 1 + M/2rho).")
