"""
Can the walk's k^2 effect account for the Carpet-3 hint if the walk's step length is not the Planck length?
Time-symmetric 3D qubit walk: omega = k (1 - c(n) k^2) for direction n, k in units of 1/step.
Convention (as in the GRB papers): v = 1 - (3/2)(E/E_QG2)^2, and v = d omega/dk = 1 - 3 c k^2  ->  E_QG2 = E_step / sqrt(2 c)
"""
import numpy as np
from scipy.linalg import expm
sx=np.array([[0,1],[1,0]],complex); sy=np.array([[0,-1j],[1j,0]]); sz=np.diag([1,-1]).astype(complex)
def omega(kv):
    kx,ky,kz=kv
    U=expm(-1j*kx/2*sx)@expm(-1j*ky/2*sy)@expm(-1j*kz*sz)@expm(-1j*ky/2*sy)@expm(-1j*kx/2*sx)
    return np.abs(np.angle(np.linalg.eigvals(U))).max()
def coeff(n,k=0.01):
    n=np.array(n,float); n/=np.linalg.norm(n); return -(omega(k*n)/k-1)/k**2
print("direction-dependent coefficient c(n) in omega = k(1 - c k^2):")
for name,n in [("x axis",[1,0,0]),("y axis",[0,1,0]),("z axis",[0,0,1]),("xy face diagonal",[1,1,0]),("xz face diagonal",[1,0,1]),("body diagonal",[1,1,1])]:
    print(f"   {name:18s} c = {coeff(n):.4f}")
rng=np.random.default_rng(0); cs=np.array([coeff(rng.normal(size=3)) for _ in range(400)])
print(f"   over random directions: min {cs.min():.4f}, max {cs.max():.4f}, mean {cs.mean():.4f}")
E_target=1.30e-7   # Ofengeim & Piran, in Planck energies (+0.56/-0.35)
for label,c in [("body diagonal",1/18),("sky average",cs.mean()),("largest",cs.max())]:
    Estep=E_target*np.sqrt(2*c)
    print(f"\nfit with {label} (c = {c:.4f}): step energy = {Estep:.2e} E_Pl = {Estep*1.22e19:.2e} GeV;"
          f" step length = {1/Estep:.2e} Planck lengths = {1.616e-35/Estep:.2e} m")
lo,hi=(1.30-0.35)*1e-7,(1.30+0.56)*1e-7
print(f"\n95% range of the hint, sky-average c: step length {1/(hi*np.sqrt(2*cs.mean())):.2e} to {1/(lo*np.sqrt(2*cs.mean())):.2e} Planck lengths")
print(f"LHAASO quadratic limit 6e-8 E_Pl -> step length must be < {1/(6e-8*np.sqrt(2*cs.max())):.2e} Planck lengths in the worst direction")
