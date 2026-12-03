"""
Deriving the read stage from load-determined ticks. Units G = c = 1, source mass M = 1, rho = relation distance
(empty-web units, P3). Ruler psi (reach R = 1/psi^2), clock alpha (tick duration T = 1/alpha).

PART 1  Clock from the carrier. Relations are carried by the massless walk (P9). In the loaded web the carrier runs
        on the web's own clock and ruler, so the time-summed influence S of a source obeys
            div( alpha psi^2 grad S ) = -4 pi M delta        (static limit of the massless wave in that clock and ruler)
        and each increment of influence rescales the tick by the same proportion:  alpha = exp(-S).
        Given only the ruler, iterate alpha -> exp(-S[alpha]) to its fixed point. Nothing about alpha is put in.
PART 2  Rulers psi = 1 + k L (relations added, counted in empty-web units): which beta and gamma come out?
PART 3  Strong equivalence principle. P1: clusters are nodes, and the read is universal (Sec. 4), so a self-gravitating
        cluster must fall like a test node. Three-body simulation with the Sec. 7 pair relation built for general k.
PART 4  A versus B: what separates an additive ruler (A) from a multiplicative ruler (B)?
"""
import numpy as np, sympy as sp
from scipy.integrate import cumulative_trapezoid, solve_ivp

# ---------------- PART 1
rho = np.geomspace(0.6, 4e4, 40000)
def clock_from_carrier(psi, iters=200):
    alpha = np.ones_like(rho)
    for _ in range(iters):
        f = 1.0/(rho**2*alpha*psi**2)                       # S' = -M / (rho^2 alpha psi^2)  (Gauss, spherical)
        tail = 1.0/rho[-1]                                   # far field: S ~ M/rho
        S = tail + cumulative_trapezoid(f[::-1], rho[::-1], initial=0)[::-1]*(-1)
        new = np.exp(-S)
        if np.max(np.abs(new-alpha)) < 1e-13: break
        alpha = 0.5*alpha + 0.5*new
    return alpha
x = 1/(2*rho)
cases = {"A: psi = 1 + L/2 (Schwarzschild ruler)": (1+x, (1-x)/(1+x)),
         "B: psi = exp(L/2) (fixed tick size)":    (np.exp(x), np.exp(-2*x))}
print("PART 1. Clock share derived from the carrier, given only the ruler")
for name, (psi, target) in cases.items():
    a = clock_from_carrier(psi)
    print(f"   {name:42s} max |alpha - expected| = {np.max(np.abs(a-target)):.1e}")
print("   A's expected clock is P5's ratio rule (1 - L/2)/(1 + L/2); B's is exp(-L).")

# ---------------- PART 2
print("\nPART 2. Ruler psi = 1 + k L: derived clock, then PPN gamma and beta (fit in weak field)")
far = rho > 200
U = 1/rho[far]
for k in [0.3, 0.5, 0.7]:
    a = clock_from_carrier(1+k/rho)
    closed = (1-(1-k)/rho)/(1+k/rho)
    c = np.polyfit(U, -a[far]**2+1, 3)                     # -g_tt + ... : 1 - alpha^2 = 2U - 2 beta U^2
    beta = -c[-3]/2; gamma = 2*k
    ok = rho > 2
    print(f"   k = {k}: clock matches (1-(1-k)L)/(1+kL) to {np.max(np.abs(a[ok]-closed[ok])):.1e} (rho > 2);  gamma = {gamma:.2f}, beta = {beta:.4f} (k + 1/2 = {k+0.5})")
print("   beta is no longer chosen: given the ruler, beta - 1 = (gamma - 1)/2 comes out of the carrier.")

# ---------------- PART 3
print("\nPART 3. Strong equivalence principle: self-gravitating pair vs test node falling toward a distant mass")
N = 3
ms = sp.symbols('m0:3', positive=True)
qs = sp.symbols('x0:3 y0:3', real=True); X = [sp.Matrix([qs[i], qs[i+3]]) for i in range(3)]
vs = sp.symbols('u0:3 w0:3', real=True); V = [sp.Matrix([vs[i], vs[i+3]]) for i in range(3)]
kk = sp.symbols('k', positive=True); gam = 2*kk; bet = kk+sp.Rational(1, 2)
Lg = 0
for i in range(N):
    Lg += ms[i]*(V[i].dot(V[i])/2 + V[i].dot(V[i])**2/8)
Ui = [sum(ms[j]/sp.sqrt((X[i]-X[j]).dot(X[i]-X[j])) for j in range(N) if j != i) for i in range(N)]
for i in range(N):
    for j in range(i+1, N):
        d = X[i]-X[j]; r = sp.sqrt(d.dot(d)); n = d/r; mm = ms[i]*ms[j]/r
        Lg += mm                                                                   # Newton, once per relation
        Lg += (2*gam+1)/2*mm*(V[i].dot(V[i])+V[j].dot(V[j]))                       # budget: clock + ruler under motion
        Lg += -2*(1+gam)*mm*V[i].dot(V[j])                                         # carried velocity: clock + move shares
        Lg += sp.Rational(1, 2)*mm*(V[i].dot(V[j]) - n.dot(V[i])*n.dot(V[j]))      # time-symmetric delay
for i in range(N):
    Lg += -(2*bet-1)/2*ms[i]*Ui[i]**2                                              # nonlinear clock read
q = list(qs); qd = list(vs)
p = [sp.diff(Lg, v) for v in qd]
Mm = sp.Matrix([[sp.diff(pi, v) for v in qd] for pi in p])
rh = sp.Matrix([sp.diff(Lg, qi) - sum(sp.diff(pi, qj)*vj for qj, vj in zip(q, qd)) for pi, qi in zip(p, q)])
fM = sp.lambdify((kk, *ms, *q, *qd), Mm, 'numpy'); fr = sp.lambdify((kk, *ms, *q, *qd), rh, 'numpy')
Mext, D, m = 1.0, 20000.0, 1.0
def run(kv, sep, binary):
    if binary: mass=(Mext,m,m); x0=[0,D+sep/2,D-sep/2]; w=np.sqrt(2*m/sep**3); w0=[0,w*sep/2,-w*sep/2]
    else:      mass=(Mext,2*m,1e-12); x0=[0,D,D+5*sep]; w0=[0,0,0]          # one node with the pair's mass
    T = 9*2*np.pi*np.sqrt(sep**3/(2*m))                                        # nine orbits of the pair
    def f(t, Y):
        qq, vv = Y[:6], Y[6:]
        acc = np.linalg.solve(np.array(fM(kv,*mass,*qq,*vv),float), np.array(fr(kv,*mass,*qq,*vv),float).ravel())
        acc[0] = acc[3] = 0.0                                                  # hold the distant mass fixed
        return np.concatenate([vv, acc])
    sol = solve_ivp(f,[0,T],np.array(x0+[0,0,0]+[0,0,0]+w0,float),rtol=1e-12,atol=1e-13,method='DOP853')
    return D-(0.5*(sol.y[1,-1]+sol.y[2,-1]) if binary else sol.y[1,-1])
for sep, ks in [(100.0,[0.25,0.5,0.75]),(200.0,[0.5])]:
    for kv in ks:
        r = run(kv,sep,True)/run(kv,sep,False)-1; Om = -1/(2*sep)
        print(f"   separation {sep:4.0f}, k = {kv:4}: passive/inertial - 1 = {r:+.2e}  ->  eta = {r/Om:+.3f}   (Nordtvedt 4 beta - gamma - 3 = 2k - 1 = {2*kv-1:+.2f})")
print("   Only k = 1/2 lets a bound cluster fall like a single node; the k = 1/2 residual shrinks as binding weakens.")

# ---------------- PART 4
print("\nPART 4. A vs B in tick terms (both have gamma = beta = 1 and eta = 0)")
L = sp.symbols('Lambda', positive=True)
for name, psi_ in [("A", 1+L/2), ("B", sp.exp(L/2))]:
    print(f"   {name}: ruler harmonic in flat relation distance? {sp.simplify(sp.diff(sp.diff(psi_.subs(L, 1/sp.Symbol('r')), sp.Symbol('r'))*sp.Symbol('r')**2, sp.Symbol('r')))==0}"
          f";  tick size T*R = {sp.simplify((1/((1-L/2)/(1+L/2)) if name=='A' else sp.exp(L))*(1/psi_**2))}")

# ---------------- PART 5
print("\nPART 5. Could the clock respond additively, alpha = 1 - S, instead of multiplicatively?")
for k in [0.5, 1.5]:
    alpha = np.ones_like(rho); psi = 1+k/rho
    for _ in range(300):
        f = 1.0/(rho**2*alpha*psi**2)
        S = 1.0/rho[-1] - cumulative_trapezoid(f[::-1], rho[::-1], initial=0)[::-1]
        alpha = 0.5*alpha + 0.5*np.clip(1-S, 1e-6, None)
    c = np.polyfit(U, 1-alpha[far]**2, 3); beta = -c[-3]/2
    print(f"   k = {k}: gamma = {2*k:.1f}, beta = {beta:.3f} (= k);  Nordtvedt 4 beta - gamma - 3 = {4*beta-2*k-3:+.2f}")
print("   Additive read: beta = k, so the equivalence principle needs k = 3/2, i.e. gamma = 3. Cassini excludes it.")
