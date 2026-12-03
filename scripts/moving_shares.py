"""
Extending the two-share energy to moving sources. Units G = c = 1, signature (-,+,+,+).
Inputs already in QWT: static shares (clock part 2L, ruler part 2 gamma L of the write, gamma = 2k), the walk's special
relativity (Sec. 3: a moving node is a boosted resting node), P8 (relations carry the source's state and rate of
change, time-symmetrically).
 1. The write of a moving source = its resting write, boosted. Which carried-velocity share appears?
 2. Two-body relation: boosted write, read by a moving node, propagated half forward / half backward in time,
    plus the nonlinear static term from the two-share energy. Compare with Einstein-Infeld-Hoffmann.
 3. Rule B as one scalar (u = e^phi, v = e^-phi) has no carried-velocity share. Test for a preferred frame:
    is the 1PN centre-of-energy theorem (boost invariance) satisfied?
 4. Rule B with a carried-velocity share: is "tick size u v = 1" the same in every frame?
"""
import sympy as sp, numpy as np
# ---------------- 1
L_, g_, w = sp.symbols('Lambda gamma w', real=True)
eta = sp.diag(-1, 1, 1, 1)
h_rest = sp.diag(2*L_, 2*g_*L_, 2*g_*L_, 2*g_*L_)            # h_00 = 2L (clock), h_ij = 2 gamma L (ruler)
G = 1/sp.sqrt(1-w**2)
Bst = sp.Matrix([[G, G*w, 0, 0], [G*w, G, 0, 0], [0, 0, 1, 0], [0, 0, 0, 1]])   # source moving at w along x
h_mov = sp.simplify(Bst.T.inv()*h_rest*Bst.inv())
h0x = sp.series(h_mov[0, 1], w, 0, 2).removeO()
print("1. Moving source's write (boost of the resting write):")
print("   carried-velocity share h_0x =", sp.factor(h0x), "  (gamma = 1: -4 L w)")
print("   covariant form: h_mu nu = 2L[ gamma eta_mu nu + (1+gamma) u_mu u_nu ]  ->  check:",
      sp.simplify(h_mov - 2*L_*(g_*eta + (1+g_)*sp.Matrix([-G, G*w, 0, 0])*sp.Matrix([-G, G*w, 0, 0]).T)) == sp.zeros(4))

# ---------------- 2
m1, m2 = sp.symbols('m1 m2', positive=True)
x1, y1, x2, y2, u1, w1, u2, w2 = sp.symbols('x1 y1 x2 y2 u1 w1 u2 w2', real=True)
X1 = sp.Matrix([x1, y1]); X2 = sp.Matrix([x2, y2]); V1 = sp.Matrix([u1, w1]); V2 = sp.Matrix([u2, w2])
d = X1-X2; r = sp.sqrt(d.dot(d)); n = d/r
v1s, v2s, v12 = V1.dot(V1), V2.dot(V2), V1.dot(V2); n1, n2 = n.dot(V1), n.dot(V2)
eps = sp.symbols('epsilon', positive=True)
def four(V): gam = 1/sp.sqrt(1-eps**2*V.dot(V)); return sp.Matrix([-gam, gam*eps*V[0], gam*eps*V[1], 0])  # lower-index u_mu
U1, U2 = four(V1), four(V2)
gm = 1                                                     # k = 1/2
# node 1 reads node 2's boosted write: (1/2) h_mu nu(2) u1^mu u1^nu / u1^0 per unit coordinate time, h from source 2
etaU1 = eta*U1                                             # raise index
hh = 2*(gm*eta + (1+gm)*U2*U2.T)                           # per unit L2 = m2/r
coupling = sp.simplify((etaU1.T*hh*etaU1)[0]/2)            # (1/2) h_mu nu u1^mu u1^nu
gam1 = 1/sp.sqrt(1-eps**2*v1s); gam2 = 1/sp.sqrt(1-eps**2*v2s)
L_lin = sp.series(m1*m2/r*coupling/(gam1*gam2), eps, 0, 3).removeO().subs(eps, 1)
L_delay = sp.Rational(1, 2)*m1*m2/r*(v12-n1*n2)            # time-symmetric propagation to 2nd order (gap9_derive check)
L_kin = sp.Rational(1, 2)*(m1*v1s+m2*v2s)+sp.Rational(1, 8)*(m1*v1s**2+m2*v2s**2)
L_nonlin = -sp.Rational(1, 2)*(m1*(m2/r)**2+m2*(m1/r)**2)   # static two-share energy, ratio read (beta = 1)
L_qwt = sp.expand(L_kin + L_lin + L_delay + L_nonlin)
L_EIH = (sp.Rational(1, 2)*(m1*v1s+m2*v2s)+sp.Rational(1, 8)*(m1*v1s**2+m2*v2s**2)+m1*m2/r
         +m1*m2/(2*r)*(3*(v1s+v2s)-7*v12-n1*n2)-m1*m2*(m1+m2)/(2*r**2))
print("\n2. Pair relation from boosted shares + time-symmetric propagation + two-share energy")
print("   boosted-write coupling to 1PN:", sp.simplify(sp.expand(L_lin*r/(m1*m2))))
print("   minus Einstein-Infeld-Hoffmann:", sp.simplify(L_qwt-L_EIH))

# ---------------- 3
print("\n3. Preferred frame? 1PN centre-of-energy theorem: d/dt sum_a E_a x_a = P, E_a = m_a(1 + v_a^2/2 - U_a/2)")
def check(L, label):
    q = [x1, y1, x2, y2]; qd = [u1, w1, u2, w2]
    p = [sp.diff(L, v) for v in qd]
    Mm = sp.Matrix([[sp.diff(pi, v) for v in qd] for pi in p])
    rh = sp.Matrix([sp.diff(L, qi)-sum(sp.diff(pi, qj)*vj for qj, vj in zip(q, qd)) for pi, qi in zip(p, q)])
    fM = sp.lambdify((m1, m2, *q, *qd), Mm); fr = sp.lambdify((m1, m2, *q, *qd), rh)
    fp = sp.lambdify((m1, m2, *q, *qd), sp.Matrix(p))
    rng = np.random.default_rng(3); out = []
    for e in [1e-2, 1e-3]:
        res = []
        for _ in range(6):
            ma, mb = rng.uniform(0.3, 0.7), 0; mb = 1-ma
            R = 1/e; th = rng.uniform(0, 6.3); xr = np.array([np.cos(th), np.sin(th)])*R
            vr = rng.normal(size=2); vr *= np.sqrt(e)/np.linalg.norm(vr)
            vc = rng.normal(size=2); vc *= np.sqrt(e)/np.linalg.norm(vc)          # whole binary also moving
            Xa, Xb = mb*xr, -ma*xr; Va, Vb = mb*vr+vc, -ma*vr+vc
            args = (ma, mb, *Xa, *Xb, *Va, *Vb)
            acc = np.linalg.solve(np.array(fM(*args), float), np.array(fr(*args), float).ravel())
            Aa, Ab = acc[:2], acc[2:]
            rr = np.linalg.norm(Xa-Xb); nn = (Xa-Xb)/rr
            Ea = ma*(1+Va@Va/2-mb/(2*rr)); Eb = mb*(1+Vb@Vb/2-ma/(2*rr))
            rdot = nn@(Va-Vb)
            dEa = ma*(Va@Aa + mb*rdot/(2*rr**2)); dEb = mb*(Vb@Ab + ma*rdot/(2*rr**2))
            dG = dEa*Xa+Ea*Va+dEb*Xb+Eb*Vb
            P = np.array(fp(*args), float).ravel(); P = P[:2]+P[2:]
            res.append(np.linalg.norm(dG-P)/(ma*mb/rr*np.sqrt(e)))           # in units of the 1PN size m1 m2 v / r
        out.append(np.mean(res))
    print(f"   {label:46s} mismatch / (1PN size): {out[0]:.1e} (field 1e-2), {out[1]:.1e} (field 1e-3)")
check(L_EIH, "A: shares with carried-velocity share (EIH)")
check(L_EIH + 4*m1*m2/r*v12, "B as one scalar: no carried-velocity share")

# ---------------- 4
print("\n4. Rule B with a carried-velocity share: is tick size u v = 1 frame-independent?")
Lam = sp.symbols('Lambda', positive=True)
gB = sp.diag(-sp.exp(-2*Lam), sp.exp(2*Lam), sp.exp(2*Lam), sp.exp(2*Lam))   # B in the source's rest frame
gw = sp.simplify(Bst.T.inv()*gB*Bst.inv())                                       # seen from a frame the source moves through
tick_rest = sp.sqrt(-gB[0, 0])*sp.sqrt(gB[1, 1])
tick_mov = sp.sqrt(-gw[0, 0])*sp.sqrt(gw[2, 2])
print("   rest frame: alpha * psi^2 =", sp.simplify(tick_rest))
print("   moving frame (clock from g_tt, ruler from transverse g_yy):",
      sp.series(sp.simplify(tick_mov), w, 0, 3).removeO().simplify())
gA = sp.diag(-((1-Lam/2)/(1+Lam/2))**2, (1+Lam/2)**4, (1+Lam/2)**4, (1+Lam/2)**4)
print("   A has no such rule to break: its energy is the static part of a frame-independent theory (Sec. 2 of the report).")
