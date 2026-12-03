"""
P5 from budget balance at the read stage (v1.0.2 framing; since v1.1.1 the read stage is derived in p9_carrier.py,
and budget balance is a consequence).

The read stage has two shares that load can change: the move factor u = psi and the clock-times-move
product v = alpha*psi. Premises:
  R1 (linear read)   u and v are each linear in the relations, so each is a sum of the walk's 1/r
                     relations (p9_relations.py) and is harmonic away from the nodes.
  R2 (budget balance) load moves budget from one share to the other and never creates or destroys it:
                     u + v = 2 (the empty-web value 1 + 1).
  N  (normalization) Lambda is the amount moved: u - v = Lambda (this defines G; G is an input).
Then u = 1 + Lambda/2, v = 1 - Lambda/2: P5 exactly.

 A. General linear read u = 1 + a L, v = 1 - (1-a) L: the PPN parameters as functions of a.
 B. Static vacuum check for one mass: the Ricci tensor of ds^2 = -(v/u)^2 dt^2 + u^4 (drho^2 + rho^2 dOmega^2)
    vanishes only at a = 1/2.
 C. Balance with unequal weights (p u + q v = const): which (p, q) pass Cassini and Mercury.
"""
import sympy as sp
t, r, th, ph, M, a, L = sp.symbols('t rho theta phi M a Lambda', positive=True)

# ---------- A. PPN from the general linear read
u = 1 + a*L; v = 1 - (1-a)*L
alpha = v/u
g00 = sp.series(-alpha**2, L, 0, 3).removeO()      # -1 + 2U - 2 beta U^2 with U = L
gam = sp.series(u**4, L, 0, 2).removeO().coeff(L, 1)/2   # g_ij = (1 + 2 gamma U) delta_ij
beta = sp.simplify(-g00.coeff(L, 2)/2)
print("A. Linear read u = 1 + a L, v = 1 - (1-a) L")
print(f"   gamma = {sp.simplify(gam)},  beta = {beta},  so beta - 1 = (gamma - 1)/2")
print(f"   balance u + v = 2  ->  a = {sp.solve(sp.Eq(u+v, 2).subs(L, 1), a)[0]}  ->  gamma = beta = 1")

# ---------- B. Ricci tensor for one mass
def ricci(g, X):
    n = len(X); ginv = g.inv()
    Gam = [[[sp.simplify(sum(ginv[i, l]*(sp.diff(g[l, j], X[k]) + sp.diff(g[l, k], X[j]) - sp.diff(g[j, k], X[l]))
             for l in range(n))/2) for k in range(n)] for j in range(n)] for i in range(n)]
    R = sp.zeros(n)
    for j in range(n):
        for k in range(n):
            R[j, k] = sp.simplify(sum(sp.diff(Gam[i][j][k], X[i]) - sp.diff(Gam[i][j][i], X[k])
                     + sum(Gam[i][i][l]*Gam[l][j][k] - Gam[i][k][l]*Gam[l][j][i] for l in range(n)) for i in range(n)))
    return R
Lr = M/r
uu = 1 + a*Lr; vv = 1 - (1-a)*Lr
X = [t, r, th, ph]
g = sp.diag(-(vv/uu)**2, uu**4, uu**4*r**2, uu**4*r**2*sp.sin(th)**2)
R = ricci(g, X)
print("\nB. Ricci tensor of the one-mass metric from the linear read")
for i in range(2):
    expr = sp.factor(sp.simplify(R[i, i]))
    print(f"   R_{i}{i} = {expr}")
print(f"   at a = 1/2: R = {sp.simplify(R.subs(a, sp.Rational(1, 2)))==sp.zeros(4)} (all components zero)")

# ---------- C. unequal weights
print("\nC. Balance p u + q v = const with u - v = L: a = q/(p+q)")
for p, q in [(1, 1), (2, 1), (1, 2), (3, 2)]:
    av = sp.Rational(q, p+q); gv = 2*av; bv = sp.Rational(1, 2)+av
    ok = abs(float(gv)-1) < 2.3e-5
    print(f"   p:q = {p}:{q}  a = {av}  gamma = {gv}  beta = {bv}  {'passes' if ok else 'fails Cassini'}")
