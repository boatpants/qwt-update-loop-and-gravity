"""
Gravitationally induced entanglement: QWT's prediction for the Bose-Marletto-Vedral experiments (SI units).

Two masses m, each put in a superposition of two positions, sit near each other for a time tau and are then
recombined. If gravity can carry quantum superposition, the masses end up entangled.

QWT's account, from the loop:
  * A node's phase advances at its update rate, m c^2 / hbar per unit time in the empty web (P7), times its clock
    share alpha (the read stage). Near another node, alpha = 1 - G m' / (c^2 d), so each pair of branches picks up
    the phase phi = G m m' tau / (hbar d): the same mechanism that slows clocks.
  * A relation is the amplitude the massless walk carries, summed over ticks (P9). Amplitudes superpose, so each
    branch of one mass writes its own load into each branch of the other: the four branch pairs keep four
    different phases, which entangles the masses. A relation that carried only a mean (a classical channel, or
    the carried energy that P9's derivation rules out) would give one phase and no entanglement.
"""
import numpy as np

G, hbar = 6.674e-11, 1.0546e-34

def run(m, dx, d, tau, label):
    # masses on the x axis; mass 1 at -d/2 -/+ dx/2, mass 2 at +d/2 -/+ dx/2
    p1 = {'L': -d/2 - dx/2, 'R': -d/2 + dx/2}
    p2 = {'L': d/2 - dx/2, 'R': d/2 + dx/2}
    phi = {(a, b): G*m*m*tau/(hbar*abs(p2[b] - p1[a])) for a in 'LR' for b in 'LR'}
    psi = np.array([np.exp(1j*phi[(a, b)]) for a in 'LR' for b in 'LR'])/2
    C = 2*abs(psi[0]*psi[3] - psi[1]*psi[2])                     # concurrence of a pure two-qubit state
    dphi = phi[('L', 'L')] + phi[('R', 'R')] - phi[('L', 'R')] - phi[('R', 'L')]
    print(f"{label}: m = {m:.0e} kg, dx = {dx*1e6:.0f} um, centres {d*1e6:.0f} um apart, tau = {tau} s")
    for (a, b), v in phi.items():
        print(f"   branches {a}{b}: separation {abs(p2[b]-p1[a])*1e6:5.0f} um, phase {v:8.3f} rad")
    print(f"   entangling phase dphi = {dphi:+.3f} rad;  concurrence = {C:.3f}  (0: none, 1: maximal)")
    print(f"   check: |sin(dphi/2)| = {abs(np.sin(dphi/2)):.3f}")
    return C

C1 = run(1e-14, 250e-6, 450e-6, 2.5, "Bose et al. (2017) parameters")
print("\nSame setup, other hold times:")
for tau in [1.0, 5.0, 10.0]:
    m, dx, d = 1e-14, 250e-6, 450e-6
    seps = [d, d + dx, d - dx, d]
    dphi = G*m*m*tau/hbar*(1/d + 1/d - 1/(d + dx) - 1/(d - dx))
    print(f"   tau = {tau:4.1f} s: concurrence = {abs(np.sin(dphi/2)):.3f}")
print("\nQWT predicts entanglement with exactly these phases. Models in which gravity is a classical channel predict")
print("none. Linearized quantum gravity predicts the same phases as QWT; what QWT adds is the mechanism, the clock")
print("share acting on a node's update rate, branch by branch, with relations carried as amplitudes (P9).")
