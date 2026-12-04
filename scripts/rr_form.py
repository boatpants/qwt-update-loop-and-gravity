"""
The form of radiation reaction, derived from the delayed writes. Units G = c = 1.

Sec. 7: each relation is propagated half toward the past and half toward the future (P8). The time-symmetric half
gives EIH; the rest, half past-directed minus half future-directed, is what this script evaluates. For a write
hbar^{mu nu} = 4 int T^{mu nu}(t -/+ R)/R d^3x' (boosted write, Sec. 7), that part is
    hbar_odd^{mu nu}(t, x) = -4 sum_{n odd} (1/n!) d^n/dt^n int T^{mu nu}(t, x') |x - x'|^(n-1) d^3x'.
Near the source, the terms that act at leading order are n = 1, 3, 5 for T^00, n = 1, 3 for T^0i, n = 1 for T^ij.

The source is a circular binary (m1, m2, separation a, omega^2 = M/a^3): T^00 and T^0i from the two nodes, and T^ij
from their motion plus, optionally, the stress of the relation between them, -m1 m2 n n / a (P1).

Test: the linearized Riemann tensor is unchanged by any change of coordinates, so two fields with the same Riemann
tensor are the same field in different coordinates. Burke-Thorne (Burke 1971): h_00 = -2 Phi_RR, nothing else, with
Phi_RR = (1/5) x^i x^j Q^(5)_ij (Q the trace-free quadrupole), so R_0i0j = (2/5) Q^(5)_ij and R_0ijk = R_ijkl = 0.
"""
import sympy as sp

t = sp.Symbol('t', real=True)
X = sp.symbols('x1 x2 x3', real=True)
xv = sp.Matrix(X)
m1, m2, a = sp.symbols('m1 m2 a', positive=True)
M = m1 + m2
w = sp.sqrt(M/a**3)
e = sp.Matrix([sp.cos(w*t), sp.sin(w*t), 0])
x1, x2 = (m2/M)*a*e, -(m1/M)*a*e
bodies = [(m1, x1, x1.diff(t)), (m2, x2, x2.diff(t))]
n12 = (x1 - x2)/a

def odd_field(with_stress):
    R2 = lambda xa: (xv - xa).dot(xv - xa)
    hb00 = -4*(sum(m*R2(xa) for m, xa, _ in bodies).diff(t, 3)/6
               + sum(m*R2(xa)**2 for m, xa, _ in bodies).diff(t, 5)/120)
    hb0 = [-4*(sum(m*v[i] for m, _, v in bodies).diff(t)
               + sum(m*v[i]*R2(xa) for m, xa, v in bodies).diff(t, 3)/6) for i in range(3)]
    Tij = sum((m*v*v.T for m, _, v in bodies), sp.zeros(3))
    if with_stress:
        Tij += -m1*m2/a*n12*n12.T
    hbij = -4*Tij.diff(t)
    # lower indices (eta = diag(-1,1,1,1)) and trace-reverse
    H = sp.zeros(4)
    H[0, 0] = hb00
    for i in range(3):
        H[0, i+1] = H[i+1, 0] = -hb0[i]
        for j in range(3):
            H[i+1, j+1] = hbij[i, j]
    tr = -H[0, 0] + sum(H[k, k] for k in range(1, 4))
    eta = sp.diag(-1, 1, 1, 1)
    return H - eta*tr/2

coords = [t] + list(X)
def riemann(h, al, be, ga, de):
    d = lambda f, p, q: f.diff(coords[p], coords[q])
    return (d(h[al, de], be, ga) + d(h[be, ga], al, de) - d(h[al, ga], be, de) - d(h[be, de], al, ga))/2

I = sum((m*xa*xa.T for m, xa, _ in bodies), sp.zeros(3))
Q = I - sp.eye(3)*I.trace()/3
R_BT = (sp.Rational(2, 5))*Q.diff(t, 5)

def compiled(with_stress):
    h = odd_field(with_stress)
    comps = {'0i0j': [[riemann(h, 0, i+1, 0, j+1) for j in range(3)] for i in range(3)],
             '0ijk': [[[riemann(h, 0, i+1, j+1, k+1) for k in range(3)] for j in range(3)] for i in range(3)],
             'ijkl': [[[[riemann(h, i+1, j+1, k+1, l+1) for l in range(3)] for k in range(3)] for j in range(3)] for i in range(3)]}
    args = (m1, m2, a, t) + X
    return {k: sp.lambdify(args, v, 'mpmath') for k, v in comps.items()}
import mpmath as mp
mp.mp.dps = 40
fBT = sp.lambdify((m1, m2, a, t), R_BT, 'mpmath')
def amax(v):
    return max(abs(x) for x in mp.matrix(v)) if not isinstance(v, list) else max(amax(u) for u in v)
def flat(v):
    return [x for u in v for x in (flat(u) if isinstance(u, list) else [u])]
print("Largest Riemann components of the odd field over 4 times and 3 points near the pair, against Burke-Thorne.")
print("v = sqrt(M/a) is the orbital speed; a leading-order match leaves a residual falling as v^2.")
for with_stress in [False, True]:
    F = compiled(with_stress)
    print(f"\n{'WITH' if with_stress else 'WITHOUT'} the pair's relation stress (P1)")
    print("      a      v     |R0i0j - BT|/BT   |R0ijk| v/BT   |Rijkl| v^2/BT")
    for av in [10, 40, 160, 640]:
        m1v, m2v = mp.mpf(1), mp.mpf(3)/5
        v = mp.sqrt((m1v+m2v)/av)
        P = 2*mp.pi/mp.sqrt((m1v+m2v)/mp.mpf(av)**3)
        bt = mp.mpf(0); d0 = mp.mpf(0); d1 = mp.mpf(0); d2 = mp.mpf(0)
        for frac in [0, 0.13, 0.41, 0.77]:
            for xs in [(0, 0, 0), (0.3*av/10, -0.2*av/10, 0.1*av/10), (av/10, 0.5*av/10, -0.7*av/10)]:
                tv = frac*P
                B = fBT(m1v, m2v, av, tv)
                bt = max(bt, max(abs(x) for x in B))
                A = F['0i0j'](m1v, m2v, av, tv, *xs)
                d0 = max(d0, max(abs(A[i][j] - B[i, j]) for i in range(3) for j in range(3)))
                d1 = max(d1, max(abs(x) for x in flat(F['0ijk'](m1v, m2v, av, tv, *xs))))
                d2 = max(d2, max(abs(x) for x in flat(F['ijkl'](m1v, m2v, av, tv, *xs))))
        print(f"   {av:4d}  {float(v):.3f}     {float(d0/bt):.3e}      {float(d1*v/bt):.3e}     {float(d2*v*v/bt):.3e}")
print("\nR_0i0j drives the reaction force at leading order; R_0ijk and R_ijkl act on a moving body only through its velocity")
print("(one and two powers of v), so their effect is higher order. With the stress, R_0i0j is Burke-Thorne's and the rest")
print("is higher order: at leading order the odd part of the delayed writes is Burke-Thorne's field in other coordinates.")
