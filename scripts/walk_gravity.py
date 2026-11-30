"""
Continuous-time quantum walk (lattice Dirac walker) where each node's
'stay/update' share alpha(x) is reduced by local capacity use:
    alpha(x) = sqrt(1 - r_s/x)        (the budget rule; INPUT)
Walk Hamiltonian: H = 1/2 {alpha, H_walk},  H_walk = sigma_x p + m sigma_z
Units: c = 1, lattice spacing = 1.  Questions (OUTPUTS):
  A. Does a resting walker's clock tick at alpha(x)?
  B. Does a walker released at rest FALL toward the mass, at Newton's rate?
  C. Do gravity and motion combine nested (multiply) or additively?
"""
import numpy as np, scipy.sparse as sps
from scipy.sparse.linalg import expm_multiply

N, m, rs = 3000, 0.5, 50.0
x = np.arange(N) + 100.0                      # sites from x=100 to 3099 (well outside r_s)
alpha = np.sqrt(1 - rs/x)

sx = sps.csr_matrix([[0,1],[1,0]]); sz = sps.csr_matrix([[1,0],[0,-1]])
Dp = (sps.diags(np.ones(N-1),1) - sps.diags(np.ones(N-1),-1)) / 2j   # p = -i d/dx (central diff)
A  = sps.diags(alpha)
Kin = 0.5*(A@Dp + Dp@A)
H = (sps.kron(Kin, sx) + sps.kron(A*m, sz)).tocsc()

def packet(x0, k0=0.0, sig=25.0):
    g = np.exp(-(x-x0)**2/(4*sig**2) + 1j*k0*x)
    E = np.sqrt(m**2 + np.sin(k0)**2); p=np.sin(k0)
    spin = np.array([E+m, p]); spin = spin/np.linalg.norm(spin)   # positive-energy spinor
    psi = np.kron(g, spin); return psi/np.linalg.norm(psi)

def pos(psi):
    pr = np.abs(psi.reshape(N,2))**2; return (pr.sum(1)*x).sum()/pr.sum()

print("A. Resting clock rate vs alpha(x)")
print("   x0     measured   alpha=sqrt(1-rs/x)")
for x0 in [300, 600, 1200, 2400]:
    psi0 = packet(x0); dt=2.0
    psi1 = expm_multiply(-1j*H*dt, psi0)
    w = -np.angle(np.vdot(psi0, psi1))/dt          # internal phase rate
    print(f"   {x0:<6d} {w/m:.5f}    {np.sqrt(1-rs/x0):.5f}")

print("\nB. Free fall from rest (x0 = 800)")
x0=800; psi=packet(x0); T=np.linspace(0,600,7)
states = expm_multiply(-1j*H, psi, start=0, stop=600, num=7, endpoint=True)
g = rs/(2*x0**2)                                    # Newton: GM/r^2 with GM = rs/2 (c=1)
print("   t     drop(sim)   drop(Newton 1/2 g t^2)")
for t,s in zip(T,states):
    print(f"   {t:<5.0f} {x0-pos(s):9.3f}   {0.5*g*t**2:9.3f}")

print("\nC. Gravity + motion in a region of fixed alpha (uniform lattice, dispersion)")
print("   alpha  v_coord  clock(sim)  nested a*sqrt(1-(v/a)^2)  additive sqrt(1-f-v^2)")
for a in [0.9, 0.6]:
    f = 1-a**2
    for k in [0.05, 0.15, 0.3]:
        h=1e-6
        om  = lambda kk: a*np.sqrt(m**2+np.sin(kk)**2)
        v = (om(k+h)-om(k-h))/(2*h)
        p = np.sin(k)
        clock = (om(k) - p*v)/m                      # phase rate along the walker's path
        nested = a*np.sqrt(1-(v/a)**2)
        additive = np.sqrt(1-f-v**2)
        print(f"   {a:<5}  {v:.4f}   {clock:.5f}     {nested:.5f}                  {additive:.5f}")
