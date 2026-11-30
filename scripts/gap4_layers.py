"""
GAP 4: two layers of relation.
 Layer 1 (universal entanglement): every pair related with equal strength eps (QWT axiom).
 Layer 2 (relation strength w_ij): strong between near nodes; this is what gap 3's neighbors were.
Question: how can layer 1 exist without wrecking 1/r?
 Way 1: layer 1 is another channel the load averages over   -> L_i weighted-average over ALL nodes too
 Way 2: layer 1 adds the same load to every node (baseline) -> L_i = L0 + (layer-2 averaging)
"""
import numpy as np, scipy.sparse as sps
from scipy.sparse.linalg import cg, LinearOperator
n=65; c0=n//2; m=n-2; N=m**3
e=np.ones(m); T=sps.diags([-e[:-1],2*e,-e[:-1]],[-1,0,1]); I=sps.eye(m)
Lap=(sps.kron(sps.kron(T,I),I)+sps.kron(sps.kron(I,T),I)+sps.kron(sps.kron(I,I),T)).tocsr()
src=np.zeros((m,m,m)); src[c0-1,c0-1,c0-1]=1.0; src=src.ravel()
def solve(epsN):
    op=LinearOperator((N,N),matvec=lambda x: Lap@x + epsN*(x-x.mean()))
    x,_=cg(op,src,rtol=1e-12,maxiter=20000); return x.reshape(m,m,m)[c0-1:,c0-1,c0-1]
base=solve(0.0)
print("Way 1: universal layer as an averaging channel (eps*N = total universal weight per node)")
print("   r    L*r (no layer 1)   eps*N=1e-3   eps*N=1e-2   eps*N=1e-1")
sols={k:solve(k) for k in [1e-3,1e-2,1e-1]}
for r in [2,4,8,12,16,24]:
    print(f"   {r:<4d} {base[r]*r:.5f}            " + "   ".join(f"{sols[k][r]*r:.5f}" for k in [1e-3,1e-2,1e-1]))
print("   -> load dies off as exp(-r/lambda), lambda = 1/sqrt(eps*N): gravity becomes short-range (Yukawa)")
print("   NOTE (review 3): this 63^3 box overstates the range (zero boundary suppresses the eps=0 reference).")
print("   On 255^3 the fit gives 10.7 and 3.22 vs 10.0 and 3.16; see review3_yukawa.py / review3_yukawa_big.py.")
for k in [1e-2,1e-1]:
    lam=1/np.sqrt(k); r1,r2=4,12
    meas=(r2-r1)/np.log((sols[k][r1]*r1/(base[r1]*r1))/(sols[k][r2]*r2/(base[r2]*r2)))
    print(f"      eps*N={k}: predicted range {lam:.2f}, measured {meas:.2f} lattice units")
print("\nWay 2: universal layer as a uniform baseline L0 added to every node")
L0=0.37
w2=base+L0
print(f"   load differences (what drives falling) identical to no-layer-1 case: max diff {np.abs(np.diff(w2)-np.diff(base)).max():.1e}")
print("   NOTE (review 3): under the ratio rule P5 a baseline does NOT cancel from clock ratios:")
print("   G_eff = G/(1-L0^2/4), gamma = 1-L0/2, beta = 1-L0/4 (see review3_baseline.py).")
print("   Fix adopted: load Lambda is measured above the baseline (P4), so L0 never enters the shares.")
