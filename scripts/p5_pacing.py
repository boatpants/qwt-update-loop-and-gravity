"""
P5 from update pacing: does the time-symmetric update fix gamma without being told?

Three pacing rules for a node's updates, with alpha the clock share (ticks of the node per coordinate tick):
  R1  one pacing for every update: coin and hops each paced once by alpha        -> hop rate alpha
  R2  write-read pacing: an internal (coin) update is paced once; a hop changes the
      node's relations, so it goes around the loop (written, then read back), each
      leg paced by alpha                                                          -> hop rate alpha^2
  R3  P5 as stated: hop rate alpha/psi^2 (reference)
 A. A massless walker (1D Weyl, H = 1/2{v(x), p}) crosses the load along a straight line past a mass;
    its extra travel time (Shapiro delay) is proportional to (1 + gamma).
 B. Solar light bending for each rule (ray optics through the hop-rate profile).
 C. Where R2 and R3 part: second order in load.
Lattice/geometric units: c = 1.
"""
import numpy as np
from scipy.integrate import quad

def alpha_P5(L): return (1-L/2)/(1+L/2)
def psi_P5(L):   return 1+L/2
rules = {"R1 one pacing (alpha)":        lambda L: alpha_P5(L),
         "R2 write-read pacing (alpha^2)": lambda L: alpha_P5(L)**2,
         "R3 P5 (alpha/psi^2)":           lambda L: alpha_P5(L)/psi_P5(L)**2}

# ---------- A. wave-packet Shapiro delay
n = 8192; X = 800.0; x = np.linspace(-X, X, n, endpoint=False); dx = x[1]-x[0]
k = 2*np.pi*np.fft.fftfreq(n, dx)
GM, b = 2.0, 40.0
Lam = GM/np.sqrt(x**2+b**2)
def run(v, T=1000.0, dt=0.05):
    psi = np.exp(-(x+600)**2/(2*15.0**2))*np.exp(1j*0.3*(x+600)) + 0j
    def H(p):
        d = lambda f: np.fft.ifft(1j*k*np.fft.fft(f))
        return -0.5j*(v*d(p) + d(v*p))
    t = 0.0
    while t < T:
        k1 = -1j*H(psi); k2 = -1j*H(psi+dt/2*k1); k3 = -1j*H(psi+dt/2*k2); k4 = -1j*H(psi+dt*k3)
        psi = psi + dt/6*(k1+2*k2+2*k3+k4); t += dt
    w = np.abs(psi)**2
    return (x*w).sum()/w.sum()
flat = run(np.ones(n))
print("A. Massless walker crossing the load (GM = 2, b = 40, lattice units): lag behind flat space")
lags = {}
for name, f in rules.items():
    lags[name] = flat - run(f(Lam))
    print(f"   {name:32s} lag {lags[name]:.4f}")
ref = lags["R3 P5 (alpha/psi^2)"]
for name in rules:
    r = lags[name]/ref
    print(f"   {name:32s} lag / P5 = {r:.4f}  ->  gamma ~ {2*r-1:.3f}")

# ---------- B. solar light bending
G, M, c, R = 6.67430e-11, 1.98892e30, 2.99792458e8, 6.957e8
def bend(vfun):
    lnn = lambda r: -np.log(vfun(G*M/(c**2*r)))
    dlnn = lambda r: (lnn(r*(1+1e-4))-lnn(r*(1-1e-4)))/(2e-4*r)
    f = lambda u: dlnn(R*np.cosh(u))*R      # z = R sinh u: (R/r) dz = R du
    return -2*quad(f, 0, 50, limit=400)[0]*206264.806
print("\nB. Solar light bending (arcsec; observed 1.75, GR 1.7512)")
for name, f in rules.items():
    print(f"   {name:32s} {bend(f):.4f}")

# ---------- C. second order
print("\nC. Hop rate expanded in load L:")
print("   R2 alpha^2     = 1 - 2L + 2.00 L^2 + ...")
print("   R3 alpha/psi^2 = 1 - 2L + 2.25 L^2 + ...")
for L in [1e-3, 1e-2, 0.1, 0.5]:
    a2 = alpha_P5(L)**2; a3 = alpha_P5(L)/psi_P5(L)**2
    print(f"   L = {L:<6}: R2 {a2:.6f}  R3 {a3:.6f}  difference {a2-a3:+.2e}")
