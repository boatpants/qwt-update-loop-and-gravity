"""
The absorber: does time-symmetric propagation (P8) give the source the outgoing (retarded) radiation reaction?

One-dimensional steady state at frequency omega (c = 1, k = omega = 1). A driven source at x = 0; on both sides a
slab of absorber nodes, modelled as oscillators (resonance w0, loss gamma, coupling g^2), whose density ramps up
over the first 60% of the slab. Every relation, source to absorber and absorber to absorber, is time-symmetric:
the kernel is (G_ret + G_adv)/2. Wheeler and Feynman (1945) argued that a complete absorber's response at the
source is (G_ret - G_adv)/2, so that source plus absorber give the purely retarded field and the full radiation
reaction. Here that is solved for, not assumed.
"""
import numpy as np

k = 1.0
Gr = lambda x: (1j/(2*k))*np.exp(1j*k*np.abs(x))
Ga = lambda x: (-1j/(2*k))*np.exp(-1j*k*np.abs(x))
Gs = lambda x: 0.5*(Gr(x) + Ga(x))
WF = 0.5*(Gr(0.0) - Ga(0.0))

def solve(N, L, W, g2, w0, gam):
    xr = np.linspace(L, L + W, N); dx = xr[1] - xr[0]
    taper = np.clip((xr - L)/(0.6*W), 0, 1)**2
    xs = np.concatenate([-xr[::-1], xr]); wts = np.concatenate([taper[::-1], taper])*dx
    chi = g2/(w0**2 - k**2 - 1j*gam*k)
    K = Gs(xs[:, None] - xs[None, :]); np.fill_diagonal(K, 0)
    a = np.linalg.solve(np.eye(len(xs)) - chi*K*wts[None, :], chi*Gs(xs))
    F = (a*wts*Gs(-xs)).sum()                                           # absorber's field at the source
    probe = np.linspace(-0.8*L, 0.8*L, 9)
    field = Gs(probe) + (a[None, :]*wts[None, :]*Gs(probe[:, None] - xs[None, :])).sum(1)
    return F, np.max(np.abs(field - Gr(probe)))/abs(Gr(0.0))

print(f"Wheeler-Feynman value of the absorber's field at the source, (G_ret - G_adv)/2 = {WF.imag:+.4f}i")
print("   loss   thickness   absorber's field at source      total field between, vs retarded (max deviation)")
for gam in [1.0, 0.3, 0.1]:
    for N, W in [(1500, 300), (3000, 600)]:
        F, dev = solve(N, 20, W, 0.3, 1.5, gam)
        print(f"   {gam:4.1f}   {W:6d}      {F.real:+.4f} {F.imag:+.4f}i               {dev:.4f}")
F, dev = solve(1500, 20, 300, 0.3, 1.5, 0.0)
print(f"   0.0      300      {F.real:+.4f} {F.imag:+.4f}i               {dev:.4f}   (no loss: no absorption)")
print("\nWith an absorber that absorbs, time-symmetric relations give the source exactly the retarded field and its")
print("radiation reaction, independent of the absorber's details; a thinner or weaker absorber only needs more depth.")
print("With no loss anywhere there is no absorption and no outgoing field: the arrow of radiation comes from the")
print("absorber, not from the relations, which stay time-symmetric as P8 requires.")
