"""
Deriving P6's direction premise: why space has the directions of one qubit's moves.

Relations are carried by the massless walk, amplitude summed over ticks (P9, derived in p9_derive.py), and P3 defines
distance from relation strength, d = l_P / w. Suppose the carrier walk had D independent directions. This script
asks, for D = 2, 3, 4, 5, whether the relations it carries give a static relation at all, and whether the P3
distances between nodes are the distances of any geometry. Lattice units l_P = 1.

Summed over ticks, the massless walk's response from one update is the lattice Green's function of its D directions,
G_D(n) = integral_0^inf exp(-2 D t) prod_k I_{n_k}(2t) dt.
"""
import numpy as np
from scipy.special import ive
from scipy.integrate import quad
from functools import lru_cache
rng = np.random.default_rng(11)

@lru_cache(maxsize=None)
def G(D, *nvec):
    nvec = tuple(sorted(abs(int(k)) for k in nvec)) + (0,)*(D - len(nvec))
    f = lambda t: np.prod([ive(k, 2*t) for k in nvec])
    return quad(f, 0, 60, limit=500)[0] + quad(f, 60, np.inf, limit=500)[0]

print("1. Does a static relation exist? Response at the source after T ticks (partial time sum)")
for D in [2, 3, 4]:
    f = lambda t: ive(0, 2*t)**D
    partial = [quad(f, 0, T, limit=500)[0] for T in [10, 100, 1000, 10000]]
    print(f"   D = {D}: " + ", ".join(f"{p:.4f}" for p in partial))
print("   D = 2 grows without bound (as ln T / 4 pi): the time sum never settles, so there is no static relation.")

print("\n2. How the relation falls with distance (axis), and the P3 distance d = 1/w it implies")
rs = np.array([4, 6, 8, 12, 16])
for D in [3, 4, 5]:
    w = np.array([G(D, r) for r in rs])
    p = np.polyfit(np.log(rs), np.log(w), 1)[0]
    d = 1/w
    print(f"   D = {D}: w falls as r^{p:.2f}; d / r^{D-2} at r = 4..16 = " + ", ".join(f"{x:.3f}" for x in d/rs**(D-2)/(d[-1]/rs[-1]**(D-2))))

print("\n3. Are the P3 distances the distances of any geometry? (Schoenberg: points with these distances exist,")
print("   in some number of dimensions, exactly when B = -1/2 J D2 J is positive semidefinite)")
def test(D, N=40, Rmax=9):
    pts = []
    while len(pts) < N:
        q = rng.integers(-Rmax, Rmax+1, D)
        if np.linalg.norm(q) <= Rmax and not any((q == s).all() for s in pts): pts.append(q)
    pts = np.array(pts)
    Dm = np.zeros((N, N))
    for i in range(N):
        for j in range(i+1, N):
            Dm[i, j] = Dm[j, i] = 1.0/G(D, *(pts[i]-pts[j]))
    J = np.eye(N) - np.ones((N, N))/N
    ev = np.sort(np.linalg.eigvalsh(-0.5*J@(Dm**2)@J))[::-1]
    return ev/ev[0]
for D in [3, 4, 5]:
    ev = test(D)
    neg = ev[ev < -1e-9]
    print(f"   D = {D}: leading eigenvalues {ev[0]:.3f}, {ev[1]:.3f}, {ev[2]:.3f}, {ev[3]:.2e};"
          f" most negative {ev[-1]:+.3f} ({len(neg)} negative)")
print("   D = 3: rank 3 up to lattice corrections, so the relations define a three-dimensional space.")
print("   D >= 4: d grows as r^(D-2), and r^a is a distance of no Euclidean space for a > 1 (Schoenberg 1938):")
print("   the relations define no geometry at all.")

print("\n4. Three directions and one qubit. Three mutually anticommuting directions need at least 2x2 matrices, and a")
print("   qubit has exactly three (gap5_qubit.py). So the carrier of relations is one qubit, and its moves are all the")
print("   directions there are. A composite node's further anticommuting matrices cannot be directions: no relation")
print("   is carried along them, so by P3 they carry no distance. They are the two mass couplings (review_fixes2.py).")
