"""
Gravitational-wave polarizations from the delayed, boosted write. Units G = c = 1.

A circular binary (m1, m2, separation a, omega^2 = M/a^3) writes into the web. Each body's write is its resting write,
boosted (Sec. 7): hbar_mu_nu = 4 m u_mu u_nu, delayed by the light travel time (P8). Far away (distance r, direction n)
the relation change at order 1/r is the retarded multipole sum
    hbar_00 = (4/r)[ sum m + d/dt sum m (n.x) + 1/2 d2/dt2 sum m (n.x)^2 ]
    hbar_0i = -(4/r)[ sum m v_i + d/dt sum m v_i (n.x) ]
    hbar_ij = (4/r)[ sum m v_i v_j + S_ij ]
S_ij is the stress of the relation between the two bodies, -m1 m2 n12_i n12_j / r12: by P1 the pair's binding energy
writes load like any other energy (the self-coupling of Sec. 7). The script runs with and without it.

A detector's nodes move by the move stage, whose classical limit is the geodesic (Sec. 4), so neighbouring nodes
separate by the tidal tensor  E_ij = R_0i0j = -1/2 (h_ij'' + n_i n_j h_00'' + n_j h_0i'' + n_i h_0j'')  (far zone).
That is what a detector registers. Test: is E transverse (E n = 0) and traceless, leaving two polarizations?
"""
import sympy as sp

t, r, th, ph = sp.symbols('t r theta phi', real=True)
m1, m2, a = sp.symbols('m1 m2 a', positive=True)
M = m1 + m2
w = sp.sqrt(M/a**3)
e = sp.Matrix([sp.cos(w*t), sp.sin(w*t), 0])
x1, x2 = (m2/M)*a*e, -(m1/M)*a*e
v1, v2 = x1.diff(t), x2.diff(t)
n = sp.Matrix([sp.sin(th)*sp.cos(ph), sp.sin(th)*sp.sin(ph), sp.cos(th)])
bodies = [(m1, x1, v1), (m2, x2, v2)]
n12 = (x1 - x2)/a

def field(with_stress):
    h00 = 4/r*(M + sum(m*(n.dot(x)) for m, x, _ in bodies).diff(t)
               + sum(m*(n.dot(x))**2 for m, x, _ in bodies).diff(t, 2)/2)
    h0 = [-4/r*(sum(m*v[i] for m, _, v in bodies) + sum(m*v[i]*n.dot(x) for m, x, v in bodies).diff(t))
          for i in range(3)]
    S = -m1*m2/a*n12*n12.T if with_stress else sp.zeros(3)
    hij = 4/r*(sum((m*v*v.T for m, _, v in bodies), sp.zeros(3)) + S)
    # trace-reverse: h = hbar - 1/2 eta trace(hbar), eta = diag(-1, 1, 1, 1)
    tr = -h00 + hij.trace()
    H00 = h00 + tr/2
    H0 = h0
    Hij = hij - sp.eye(3)*tr/2
    E = sp.zeros(3)
    for i in range(3):
        for j in range(3):
            E[i, j] = -sp.Rational(1, 2)*(Hij[i, j].diff(t, 2) + n[i]*n[j]*H00.diff(t, 2)
                                          + n[j]*H0[i].diff(t, 2) + n[i]*H0[j].diff(t, 2))
    return E

# GR's quadrupole answer: E = -1/2 d2/dt2 h^TT, h^TT = (2/r) Lambda(n) Q''
Q = sum((m*(3*x*x.T - sp.eye(3)*(x.dot(x))) for m, x, _ in bodies), sp.zeros(3))/3
P = sp.eye(3) - n*n.T
def TT(A):
    return P*A*P - P*(P*A).trace()/2
E_GR = -sp.Rational(1, 2)*TT((2/r)*Q.diff(t, 4))

eth = sp.Matrix([sp.cos(th)*sp.cos(ph), sp.cos(th)*sp.sin(ph), -sp.sin(th)])
eph = sp.Matrix([-sp.sin(ph), sp.cos(ph), 0])
vals = {m1: sp.Rational(1), m2: sp.Rational(3, 5), a: 10, r: 1}
pts = [(0.0, 0.0), (0.7, 0.3), (1.2, 2.1), (sp.pi/2, 0.4)]
times = [0.0, 13.0, 41.0]

for with_stress in [False, True]:
    E = field(with_stress)
    print(f"\n{'WITH' if with_stress else 'WITHOUT'} the pair's relation stress S_ij (P1)")
    worst = {'longitudinal |E n|': 0, 'trace |E_ii|': 0, '|E - E_GR|': 0}
    scale = 0
    for (thv, phv) in pts:
        for tv in times:
            sub = {**vals, th: thv, ph: phv, t: tv}
            En = (E*n).subs(sub).evalf()
            Ev = E.subs(sub).evalf(); Eg = E_GR.subs(sub).evalf()
            scale = max(scale, max(abs(c) for c in Eg))
            worst['longitudinal |E n|'] = max(worst['longitudinal |E n|'], max(abs(c) for c in En))
            worst['trace |E_ii|'] = max(worst['trace |E_ii|'], abs(Ev.trace()))
            worst['|E - E_GR|'] = max(worst['|E - E_GR|'], max(abs(c) for c in (Ev - Eg)))
    for k, vv in worst.items():
        print(f"   max {k:20s} = {float(vv):.3e}   (GR tidal amplitude ~ {float(scale):.3e})")

# Pattern with the stress: plus and cross amplitudes against inclination
E = field(True)
print("\nPlus and cross amplitudes (E_theta_theta = -E_phi_phi, E_theta_phi), relative to face-on, vs inclination iota = theta")
for thv in [0.0, 0.5, 1.0, sp.pi/2]:
    best = {}
    quarter = sp.pi/(4*w.subs(vals))                     # quarter period of the 2-omega wave
    for key, (u1, u2) in {'+': (eth, eth), 'x': (eth, eph)}.items():
        amp2 = 0
        for tv in [0, quarter]:
            sub = {**vals, th: thv, ph: 0.2, t: tv}
            Ev = E.subs(sub).evalf()
            amp2 += ((u1.subs(sub).T*Ev*u2.subs(sub))[0])**2
        best[key] = sp.sqrt(amp2)
    sub = {**vals, th: thv, ph: 0.2, t: 5}
    Ev = E.subs(sub).evalf()
    assert abs((eth.subs(sub).T*Ev*eth.subs(sub))[0] + (eph.subs(sub).T*Ev*eph.subs(sub))[0]) < 1e-12
    if thv == 0.0:
        ref = best['+']
    c = float(sp.cos(thv))
    print(f"   iota = {float(thv):.3f}: plus {float(best['+']/ref):.4f} (GR (1+cos^2)/2 = {(1+c*c)/2:.4f}),"
          f" cross {float(best['x']/ref):.4f} (GR cos = {c:.4f})")
print("   E_theta_theta + E_phi_phi = 0 at every sample: no breathing mode.")
