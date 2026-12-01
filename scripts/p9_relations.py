"""
P9: relation strength from the walk, and the 3D embedding check.

Premise tested: a relation's strength is the total influence one node's update carries to another,
summed over all ticks, with influence propagated by the massless walk at c (Sec. 7's delayed writes).

 A. Time-summed propagation on a 3D lattice: a single update at the origin, propagated by the walk's
    second-order (wave) form, summed over ticks, equals the lattice Laplace Green's function.
 B. That Green's function is 1/(4 pi r) in every direction: w = 4 pi l_P G -> l_P / r (P9).
 C. The same construction in 2D and 4D gives log r and 1/r^2: the 1/r law is tied to three directions.
 D. Schoenberg / Young-Householder test. From relation strengths alone, d_ij = l_P / w_ij (P3),
    B = -1/2 J D^2 J. Points in 3D exist iff B is positive semidefinite with rank <= 3.
    No coordinates are used to build w_ij beyond the walk's own adjacency (which lattice site a node is on).
Lattice units: l_P = 1, c = 1.
"""
import numpy as np, scipy.sparse as sps
from scipy.sparse.linalg import cg
from scipy.special import ive
from scipy.integrate import quad
from functools import lru_cache
rng = np.random.default_rng(7)

def lap_green(n, dim):
    """Dirichlet lattice Green's function, -Lap G = delta at the box centre (n sites per side)."""
    e = np.ones(n); T = sps.diags([-e[:-1], 2*e, -e[:-1]], [-1, 0, 1]); I = sps.eye(n)
    L = None
    for k in range(dim):
        ops = [I]*dim; ops[k] = T
        M = ops[0]
        for o in ops[1:]: M = sps.kron(M, o)
        L = M if L is None else L + M
    src = np.zeros((n,)*dim); src[(n//2,)*dim] = 1.0
    x, info = cg(L.tocsr(), src.ravel(), rtol=1e-12, maxiter=20000)
    return x.reshape((n,)*dim)

@lru_cache(maxsize=None)
def G_inf(*nvec):
    """Exact infinite-lattice Green's function, -Lap G = delta, simple (hyper)cubic lattice in len(nvec) dims:
       G(n) = int_0^inf prod_k exp(-2t) I_{n_k}(2t) dt."""
    f = lambda t: np.prod([ive(abs(k), 2*t) for k in nvec])
    return quad(f, 0, 50, limit=400)[0] + quad(f, 50, np.inf, limit=400)[0]

# ---------- A. time-summed walk propagation = Laplace Green's function (3D)
n = 161; c0 = n//2; dt = 0.5
u_prev = np.zeros((n, n, n)); u = np.zeros((n, n, n)); S = np.zeros((n, n, n))
u[c0, c0, c0] = dt            # one update at the origin: unit impulse, u_t jumps by 1
def lap(a):
    out = -6*a
    for ax in range(3): out += np.roll(a, 1, ax) + np.roll(a, -1, ax)
    return out
steps = 240                   # t = 120: wall reflections reach r = 16 only at t ~ 144
for _ in range(steps):
    S += u*dt
    u_next = 2*u - u_prev + dt*dt*lap(u)
    u_prev, u = u, u_next
print("A. Time-summed propagation of one update vs lattice Green's function (along an axis)")
for r in [2, 4, 8, 12, 16]:
    print(f"   r={r:2d}: summed walk {S[c0+r, c0, c0]:.5f}   Green {G_inf(r,0,0):.5f}")

# ---------- B. isotropy and the 1/r law
print("\nB. 4 pi r G(r) along three directions (-> 1 means w = l_P / r)")
for r in [2, 4, 8, 16, 24]:
    ax = G_inf(r,0,0)*4*np.pi*r
    k = int(round(r/np.sqrt(2))); fd = G_inf(k,k,0)*4*np.pi*np.sqrt(2)*k
    m = int(round(r/np.sqrt(3))); bd = G_inf(m,m,m)*4*np.pi*np.sqrt(3)*m
    print(f"   r~{r:2d}: axis {ax:.4f}   face diagonal {fd:.4f}   body diagonal {bd:.4f}")

# ---------- C. other dimensions
print("\nC. Fall-off exponent of the summed influence, fit over r = 4..12")
G2 = lap_green(401, 2)
rs = np.arange(4, 13)
s3 = np.polyfit(np.log(rs), np.log([G_inf(r,0,0) for r in rs]), 1)[0]
s4 = np.polyfit(np.log(rs), np.log([G_inf(r,0,0,0) for r in rs]), 1)[0]
c2 = 200; d2 = [G2[c2+r, c2] for r in rs]
s2 = np.polyfit(np.log(rs), d2, 1)[0]
print(f"   3D: G ~ r^{s3:.3f}   (1/r)")
print(f"   4D: G ~ r^{s4:.3f}   (1/r^2)")
print(f"   2D: G ~ {s2:.3f} ln r (logarithm, no power law)")

# ---------- D. embedding from relations alone
def gram_eigs(D):
    N = len(D); J = np.eye(N) - np.ones((N, N))/N
    return np.sort(np.linalg.eigvalsh(-0.5*J@(D**2)@J))[::-1]
def report(name, ev):
    lead = ev[0]
    print(f"   {name:44s} top: {ev[0]/lead:.3f} {ev[1]/lead:.3f} {ev[2]/lead:.3f} | 4th {ev[3]/lead:+.2e} | most negative {ev[-1]/lead:+.2e}")

N = 40; Rmax = 20
pts = []
while len(pts) < N:
    p = rng.integers(-Rmax, Rmax+1, 3)
    if np.linalg.norm(p) <= Rmax and not any((p == q).all() for q in pts): pts.append(p)
pts = np.array(pts)
def w3(dx):                   # relation strength from the summed walk influence, by lattice displacement
    a = sorted(np.abs(dx).tolist())
    return 4*np.pi*G_inf(*a)
Dw = np.zeros((N, N)); Dt = np.zeros((N, N))
for i in range(N):
    for j in range(i+1, N):
        Dw[i, j] = Dw[j, i] = 1.0/w3(pts[i]-pts[j])            # P3: d = l_P / w
        Dt[i, j] = Dt[j, i] = np.linalg.norm(pts[i]-pts[j])     # for comparison only
print(f"\nD. Schoenberg test, {N} nodes; eigenvalues of B = -1/2 J D^2 J, scaled by the largest")
report("relations from the summed 3D walk (P3 only)", gram_eigs(Dw))
report("exact Euclidean distances (reference)", gram_eigs(Dt))
rel = np.abs(Dw - Dt)[np.triu_indices(N, 1)]/Dt[np.triu_indices(N, 1)]
print(f"   relation distance vs lattice displacement: median diff {np.median(rel):.2e}, max {rel.max():.2e} (max at shortest pairs)")
R = rng.uniform(0.02, 0.5, (N, N)); R = (R+R.T)/2
report("arbitrary relation strengths", gram_eigs(1.0/R + 0*np.eye(N) - np.diag(np.diag(1.0/R))))
D4 = np.zeros((N, N))
for i in range(N):
    for j in range(i+1, N):
        D4[i, j] = D4[j, i] = np.linalg.norm(pts[i]-pts[j])**2   # a 1/r^2 (4D-type) carrier read through P3
report("1/r^2 carrier (as in 4D)", gram_eigs(D4))
