"""
GR or unimodular gravity? Self-coupling of the boosted write gives one or the other (Deser 1970; Barcelo et al. 2014).
Classically they differ in one thing: in GR the cosmological constant is a coupling, and a constant vacuum energy
(T_mu_nu = -rho g_mu_nu, w = -1) adds to it; in unimodular gravity the field equations are trace-free, a constant
vacuum energy drops out, and the cosmological constant appears only as a constant of integration.
Which one QWT gives depends on whether anything in the loop can write a w = -1 source or a source-free uniform term.
Units G = c = 1 unless stated.
"""
import sympy as sp

# ---------------- 1. What nodes and relations can write: the equation of state w = p / rho
t = sp.Symbol('t', real=True)
m1, m2, a = sp.symbols('m1 m2 a', positive=True)
M = m1 + m2
w_ = sp.sqrt(M/a**3)
e = sp.Matrix([sp.cos(w_*t), sp.sin(w_*t), 0])
x1, x2 = (m2/M)*a*e, -(m1/M)*a*e
v1, v2 = x1.diff(t), x2.diff(t)
kin = m1*v1*v1.T + m2*v2*v2.T
stress = -m1*m2/a*((x1 - x2)/a)*((x1 - x2)/a).T
P = 2*sp.pi/w_
def avg(expr):
    return sp.simplify(sp.integrate(expr, (t, 0, P))/P)
p_with = avg((kin + stress).trace())/3
p_without = avg(kin.trace())/3
print("1. Pressure of a bound pair (orbit average of the integrated stress), per unit of its mass-energy M")
print(f"   with the pair's relation stress (P1): w = {sp.simplify(p_with/M)}")
print(f"   kinetic part alone:                    w = {sp.simplify(p_without/M)}  (= mu v^2 / 3M, mu the reduced mass)")
print("   A massless node (P7, theta = 0): w = 1/3. Bound clusters: w = 0 (virial). So anything nodes and relations")
print("   write has 0 <= w <= 1/3. A cosmological constant needs w = -1, and P1 leaves no field to supply a")
print("   zero-point vacuum energy.")

# ---------------- 2. A source-free uniform write is removed by P4
print("\n2. A uniform write with no source. P4 measures load above the baseline, so a uniform load writes nothing.")
print("   It has to: inside the read rule a uniform load L0 shifts gamma by -L0/2 (review3_baseline.py), and Cassini")
print("   allows |gamma - 1| < 2.3e-5. The universe's own uniform load out to the Hubble radius c/H, at density")
print("   Omega times the critical density 3H^2/8 pi G, is L0 = 2 pi G rho (c/H)^2 / c^2 = (3/4) Omega.")
for Om in [0.05, 0.3, 1.0]:
    print(f"   Omega = {Om:4.2f}: L0 = {0.75*Om:.3f}, which would give gamma - 1 = {-0.375*Om:+.3f}")
print("   So no uniform term can enter the write, whatever its origin: a cosmological constant cannot be a coupling")
print("   in the loop. It can enter only as a constant of integration of the self-coupled field equations.")

# ---------------- 3. Unimodular field equations: constant vacuum energy drops out; Lambda is an integration constant
tt, r, th, ph, L, rho = sp.symbols('t r theta phi Lambda rho', real=True)
X = [tt, r, th, ph]
f = 1 - L*r**2/3
g = sp.diag(-f, 1/f, r**2, r**2*sp.sin(th)**2)
gi = g.inv()
Gam = [[[sum(gi[al, d]*(g[d, b].diff(X[c]) + g[d, c].diff(X[b]) - g[b, c].diff(X[d])) for d in range(4))/2
         for c in range(4)] for b in range(4)] for al in range(4)]
Ric = sp.zeros(4)
for b in range(4):
    for c in range(4):
        Ric[b, c] = sp.simplify(sum(Gam[al][b][c].diff(X[al]) - Gam[al][b][al].diff(X[c])
                    + sum(Gam[al][al][d]*Gam[d][b][c] - Gam[al][c][d]*Gam[d][b][al] for d in range(4)) for al in range(4)))
Rs = sp.simplify(sum(gi[i, j]*Ric[i, j] for i in range(4) for j in range(4)))
traceless = (Ric - g*Rs/4).applyfunc(sp.simplify)
print("\n3. Unimodular equations R_mu_nu - g R/4 = 8 pi (T_mu_nu - g T/4), for the de Sitter metric with any Lambda:")
print("   trace-free part of Ricci:", "zero for every Lambda" if traceless == sp.zeros(4) else traceless)
T_vac = -rho*g
T_trace = sum(gi[i, j]*T_vac[i, j] for i in range(4) for j in range(4))
print("   a constant vacuum energy T = -rho g has trace-free part",
      "zero" if (T_vac - g*T_trace/4).applyfunc(sp.simplify) == sp.zeros(4) else "nonzero", ": it drops out.")
print(f"   The Bianchi identity then gives R + 8 pi T = const; here R = {Rs}, so Lambda is that constant, fixed by the")
print("   state of the universe rather than by any coupling. In GR the same vacuum energy would shift Lambda by 8 pi rho.")

# ---------------- 4. Scale of what drops out
lP, rhoP = 1.616e-35, 5.155e96          # Planck length (m), Planck density (kg/m^3)
rho_obs = 5.8e-27                        # observed dark-energy density (kg/m^3), Planck 2018 Omega_L ~ 0.69
print("\n4. Scale. A zero-point vacuum energy cut off at the Planck scale would be rho ~ rho_Pl = 5.2e96 kg/m^3,")
print(f"   {rhoP/rho_obs:.1e} times the observed {rho_obs:.1e} kg/m^3. In QWT it neither exists (P1) nor could gravitate")
print("   if it did (P4, unimodular), so the mismatch does not arise. The observed value is the integration constant;")
print("   QWT does not yet predict it.")
