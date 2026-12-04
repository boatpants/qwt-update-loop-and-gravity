"""
Self-coupling inside the loop: what QWT supplies to Deser's theorem, checked directly. Units G = c = 1.

The boosted write couples to energy-momentum. It is consistent only if what it couples to is conserved, and nodes
alone are not: they accelerate. P1 says the relations' own energy writes load too. This script checks that the
relations' energy-momentum, taken from the same two-share energy that fixes the read (Sec. 3.4), is exactly what
restores conservation, so the write's coupling to all energy is the loop's own, not an assumption.

  A. The two-share energy's density and stress (symbolic), and its divergence.
  B. Its stress integrated over all space for two nodes: the pair stress S_ij used in gw_polarizations.py and
     rr_form.py (computed, not inserted).
  C. Nodes plus relations: the tensor virial theorem, int (T_ij + t_ij) = 1/2 d^2 I_ij/dt^2, which is what makes
     the outgoing part transverse and Burke-Thorne's.
"""
import numpy as np, sympy as sp
from scipy.integrate import quad

# ---------------- A. Density and stress of the two-share energy E = (1/2 pi) int grad u . grad v
x, y, z = sp.symbols('x y z', real=True)
X = (x, y, z)
U = sp.Function('U')(x, y, z)                         # load potential, Lap U = -4 pi rho
u, v = 1 + U/2, 1 - U/2                               # the two shares to first order (u = psi, v = alpha psi)
grad = lambda f: [f.diff(s) for s in X]
gu, gv = grad(u), grad(v)
dot = sum(a*b for a, b in zip(gu, gv))
density = sp.simplify(dot/(2*sp.pi))
t = sp.Matrix(3, 3, lambda i, j: -(gu[i]*gv[j] + gu[j]*gv[i] - (1 if i == j else 0)*dot)/(2*sp.pi))
newton = sp.Matrix(3, 3, lambda i, j: (U.diff(X[i])*U.diff(X[j]) - (1 if i == j else 0)*sum(U.diff(s)**2 for s in X)/2)/(4*sp.pi))
print("A. Two-share energy density:", density, " (Newtonian field energy -|grad U|^2 / 8 pi)")
print("   its stress t_ij = -(1/2pi)(d_i u d_j v + d_j u d_i v - delta_ij grad u.grad v) equals the Newtonian")
print("   gravitational stress (1/4pi)(d_i U d_j U - delta_ij |grad U|^2 / 2):", sp.simplify(t - newton) == sp.zeros(3))
rho = -sum(U.diff(s, 2) for s in X)/(4*sp.pi)
div = [sp.simplify(sum(t[i, j].diff(X[j]) for j in range(3)) + rho*U.diff(X[i])) for i in range(3)]
print("   d_j t_ij + rho d_i U =", div, ": the relations take up exactly the force the nodes feel, so")
print("   d_t(rho v_i) + d_j(rho v_i v_j + t_ij) = 0. Nodes alone (without t) are not conserved.")

# ---------------- B. Integrated stress for two point nodes, computed in Fourier space
# int d_i U1 d_j U2 d^3x = 16 pi^2 m1 m2 int d^3k/(2pi)^3 k_i k_j / k^4 exp(i k.r), r = r n along z;
# a Gaussian factor exp(-k^2 s^2) softens the nodes (s -> 0 recovers point nodes).
def I_ij(comp, r, s):
    def integrand_k(k):
        q = k*r
        if q < 1e-4:
            A = 2/3 - q**2/5
        else:
            A = 2*(np.sin(q)/q + 2*np.cos(q)/q**2 - 2*np.sin(q)/q**3)              # int_-1^1 c^2 cos(qc) dc
        ang = 2*np.pi*(A if comp == 'zz' else (2*np.sin(q)/q - A)/2 if q >= 1e-4 else (2 - A)/2)
        return ang*np.exp(-(k*s)**2)                                           # k^2 dk * k_i k_j / k^4 -> ang
    val = quad(integrand_k, 0, 60/s, limit=2000)[0]
    return 16*np.pi**2*val/(2*np.pi)**3
r, s = 1.0, 0.02
Izz, Ixx = I_ij('zz', r, s), I_ij('xx', r, s)
tr = Izz + 2*Ixx
t_zz = (2*Izz - tr)/(4*np.pi); t_xx = (2*Ixx - tr)/(4*np.pi)
print(f"\nB. Integrated cross stress of two nodes (m1 = m2 = 1, separation 1, along z), from the two-share energy:")
print(f"   int t_zz = {t_zz:+.5f}   (pair stress -m1 m2 n_z n_z / r = -1)")
print(f"   int t_xx = {t_xx:+.5f}   (0)")
print("   The pair stress S_ij used for the polarizations and the radiation-reaction form is the two-share energy's.")

# ---------------- C. Nodes plus relations satisfy the tensor virial theorem (circular binary, symbolic)
tt = sp.Symbol('t', real=True)
m1, m2, a = sp.symbols('m1 m2 a', positive=True)
M = m1 + m2; w = sp.sqrt(M/a**3)
e = sp.Matrix([sp.cos(w*tt), sp.sin(w*tt), 0])
x1, x2 = (m2/M)*a*e, -(m1/M)*a*e
Tkin = m1*x1.diff(tt)*x1.diff(tt).T + m2*x2.diff(tt)*x2.diff(tt).T
S = -m1*m2/a*((x1 - x2)/a)*((x1 - x2)/a).T
I = m1*x1*x1.T + m2*x2*x2.T
print("\nC. Tensor virial theorem, int(T_ij + t_ij) - 1/2 d^2 I_ij / dt^2:")
print("   nodes + relations:", sp.simplify(Tkin + S - I.diff(tt, 2)/2) == sp.zeros(3))
print("   nodes alone: residual", sp.simplify((Tkin - I.diff(tt, 2)/2)[0, 0]), "(xx component)")

print("\nSo the write's source is conserved only with the relations' energy-momentum, and that energy-momentum is the")
print("two-share energy's. This is the first step of the self-coupling; its effects are checked in the loop where they")
print("act (light bending's 2 and Schwarzschild to all orders from the read; Nordtvedt eta for clusters; the two")
print("polarizations; the radiation-reaction form). Resumming all orders is Deser's theorem (Deser 1970).")
