"""
Deriving P9 (relations are carried by the massless walk, summed over ticks) from P1, P4, P6 and P8.

P1: no field and no background space, so whatever carries a node's update to another node is made of the theory's
own dynamics. P6: that dynamics is the qubit walk. So the carrier is a walk. The walk leaves four choices, and this
script tests each against P8 (relations propagate at c and are time-symmetric) and P4 (load is a linear sum):
  A. massless or massive carrier (coin angle theta)
  B. what is counted: amplitude (linear response) or probability (occupation)
  C. quantum walk or classical random walk
  D. one tick or summed over ticks
Lattice units l_P = 1, c = 1; periodic lattice, Green's functions by FFT.
"""
import numpy as np, sys
sys.argv=[sys.argv[0]]
from functools import lru_cache
from scipy.special import ive
from scipy.integrate import quad
from numpy.fft import fftn, ifftn, fftfreq
rng = np.random.default_rng(3)

n = 96
k1 = 2*np.pi*fftfreq(n)
KX, KY, KZ = np.meshgrid(k1, k1, k1, indexing='ij')
lapk = (2 - 2*np.cos(KX)) + (2 - 2*np.cos(KY)) + (2 - 2*np.cos(KZ))       # -Laplacian in k space
c0 = 0

@lru_cache(maxsize=None)
def G_inf(*nvec):
    """Exact infinite-lattice Green's function of -Lap (as in p9_relations.py)."""
    f = lambda t: np.prod([ive(abs(k), 2*t) for k in nvec])
    return quad(f, 0, 50, limit=400)[0] + quad(f, 50, np.inf, limit=400)[0]
class Ginf:
    def __getitem__(self, idx):
        d = [min(int(i) % n, n - int(i) % n) for i in idx]
        return G_inf(*sorted(d))

def gram_eigs(D):
    N = len(D); J = np.eye(N) - np.ones((N, N))/N
    return np.sort(np.linalg.eigvalsh(-0.5*J@(D**2)@J))[::-1]
N = 40; Rmax = 18
pts = []
while len(pts) < N:
    p = rng.integers(-Rmax, Rmax+1, 3)
    if np.linalg.norm(p) <= Rmax and not any((p == q).all() for q in pts): pts.append(p)
pts = np.array(pts)
def embed(G, label):
    """Relations w = 4 pi G(displacement); P3 distance d = 1/w; Schoenberg eigenvalues."""
    D = np.zeros((N, N))
    for i in range(N):
        for j in range(i+1, N):
            dx = (pts[i]-pts[j]) % n
            D[i, j] = D[j, i] = 1.0/(4*np.pi*G[tuple(dx)])
    ev = gram_eigs(D); lead = ev[0]
    print(f"   {label:40s} 3D embedding: 4th eigenvalue {ev[3]/lead:+.2e}, most negative {ev[-1]/lead:+.2e}")

def axis_profile(G, rs):
    return np.array([G[r, 0, 0] for r in rs])

# ---------------- A. massless vs massive carrier: the time-summed static response
print("A. Carrier mass. Summed over ticks, the walk's wave form u'' = Lap u - theta^2 u gives (-Lap + theta^2) G = delta")
rs = np.arange(2, 21, 2)
for theta in [0.0, 0.05, 0.2]:
    if theta == 0:
        G = Ginf()                                            # exact, no box
        prof = np.array([G_inf(int(r), 0, 0) for r in rs])
    else:
        G = np.real(ifftn(1.0/(lapk + theta**2)))             # screened: the box does not matter
        prof = axis_profile(G, rs)
    rG = 4*np.pi*rs*prof
    fit = np.polyfit(rs[2:], np.log(rG[2:]), 1)[0]
    print(f"   theta = {theta:4.2f}: 4 pi r G at r = 4, 10, 20: {rG[1]:.4f}, {rG[4]:.4f}, {rG[9]:.4f}"
          f"   decay rate of r G {-fit:.4f} (Yukawa predicts {theta:.4f})")
    embed(G, f"theta = {theta}")
print("   A massive carrier screens the relation over l_P/theta. For an electron (theta = 4.2e-23) that is 4e-13 m;")
print("   gravity is 1/r from 52 micrometres (Lee et al. 2020) to the Solar System. Its static part also does not")
print("   propagate at c (group velocity k/sqrt(k^2 + theta^2) -> 0 as k -> 0), against P8. The carrier is massless.")

# ---------------- B. amplitude vs probability: the massless qubit walk H = sigma . sin(k)
print("\nB. What is counted. One update at the origin, propagated by the massless wave form, T ticks")
print("   amplitude response: summed u (linear in the source)   vs   carried energy: summed u_t^2 + |grad u|^2")
T = 60
sq = np.sqrt(lapk); sq_safe = np.where(lapk == 0, 1, sq)
src2 = np.zeros((n, n, n)); src2[6, 0, 0] = 1.0; S2 = fftn(src2)
EA = np.zeros((n, n, n)); EB = np.zeros((n, n, n)); EAB = np.zeros((n, n, n))
grads = [1 - np.exp(-1j*K) for K in (KX, KY, KZ)]
def energy(uk, utk):
    e = np.real(ifftn(utk))**2
    for g in grads: e += np.real(ifftn(g*uk))**2
    return e
for t in range(1, T):
    uA = np.sin(t*sq)/sq_safe; uA[0, 0, 0] = t; utA = np.cos(t*sq)
    uB, utB = uA*S2, utA*S2
    EA += energy(uA, utA); EB += energy(uB, utB); EAB += energy(uA + uB, utA + utB)
Xd = np.minimum(np.arange(n), n - np.arange(n))
X, Y, Z = np.meshgrid(Xd, Xd, Xd, indexing='ij'); R = np.sqrt(X**2 + Y**2 + Z**2)
rr = np.arange(4, 21); shell = []
for r0 in rr:
    sel = (R >= r0 - 0.5) & (R < r0 + 0.5); shell.append(EA[sel].mean())
expo = np.polyfit(np.log(rr), np.log(shell), 1)[0]
print(f"   carried energy summed over {T} ticks falls as r^{expo:.2f} (r = 4..20): a 1/r^2 relation, whose distances")
print("   fail the 3D embedding (p9_relations.py: most negative eigenvalue -0.28). The amplitude sum is 1/r (part A).")
cross = np.abs(EAB - EA - EB).sum()/(EA + EB).sum()
print(f"   two sources: energy is not additive, |E_AB - E_A - E_B| / (E_A + E_B) = {cross:.3f}; amplitudes add exactly.")
print("   P4's load is a linear sum over sources, so the relation is the amplitude response.")

# ---------------- C. quantum walk vs classical random walk
print("\nC. Quantum or classical. Arrival time of one update at distance r (peak of the response at r)")
tmax = 300
rlist = [4, 8, 16]
lam = 1 - lapk/6
wave = {r: [] for r in rlist}; diff = {r: [] for r in rlist}
lamt = np.ones_like(lapk)
smooth = np.exp(-1.5**2*lapk/2)          # source smoothed over ~1.5 sites, so lattice-scale modes do not dominate
for t in range(1, tmax):
    lamt = lamt*lam
    if t < 60:
        Gt = np.real(ifftn(smooth*np.sin(t*sq)/sq_safe))
        for r in rlist: wave[r].append(abs(Gt[r, 0, 0]))
    Pt = np.real(ifftn(smooth*lamt))
    for r in rlist: diff[r].append(Pt[r, 0, 0])
for r in rlist:
    print(f"   r = {r:2d}: quantum (wave) peak at t = {1+int(np.argmax(wave[r])):3d}   classical (diffusion) peak at t = {1+int(np.argmax(diff[r])):3d}")
print("   The quantum walk's influence arrives at t ~ r (speed c, and reversible). Diffusion arrives at t ~ r^2 and")
print("   is not time-symmetric, against P8. Its time sum is also 1/r, so the 1/r law alone does not pick the carrier: P8 does.")

# ---------------- D. one tick vs summed
print("\nD. One tick or summed. Every node updates every tick (P6, P7), so what a node registers from a resting source")
print("   is the sum of all its past updates' arrivals: the time sum. One tick's influence reaches only nodes within")
print("   that tick's light cone and changes from tick to tick, so it cannot be a static relation strength.")

print("\nRESULT. P1 + P6: the carrier is the walk. P8: massless (A) and quantum, not diffusive (C). P4: amplitude, not")
print("carried energy (B). A source updating every tick: summed over ticks (D). That is P9; with it, 1/r and the 3D embedding")
print("follow (p9_relations.py). Remaining identification: a relation's strength is the source state and rate of change")
print("it carries, which is P8's own wording; an update is a change of rate, so the response is the wave form's.")
