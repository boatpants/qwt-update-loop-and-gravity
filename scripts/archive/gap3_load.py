"""
GAP 3: alpha from node load, with NO gravity law put in.
Web: 3D lattice of nodes (distance still lattice-given; that's gap 5).
Only rule: each node's load = average load of its related neighbors + what its own matter contributes:
    L_i = ( sum_{j in 6 nbrs} L_j + s_i ) / 6        (edges of the box: L = 0, the far web)
The web's settled state is computed with conjugate gradients (same unique state the local rule
settles into; part D confirms that on a small web by running the local rule itself).
Update share from load (budget rule): alpha^2 = 1 - 2 L.
"""
import numpy as np, scipy.sparse as sps, time
from scipy.sparse.linalg import cg
def settled(src):
    n=src.shape[0]; m=n-2
    e=np.ones(m); T=sps.diags([-e[:-1],2*e,-e[:-1]],[-1,0,1]); Id=sps.eye(m)
    A=(sps.kron(sps.kron(T,Id),Id)+sps.kron(sps.kron(Id,T),Id)+sps.kron(sps.kron(Id,Id),T)).tocsr()
    x,info=cg(A,src[1:-1,1:-1,1:-1].ravel(),rtol=1e-11,maxiter=5000)
    L=np.zeros_like(src); L[1:-1,1:-1,1:-1]=x.reshape(m,m,m); return L
n=129; c0=n//2
I,J,K=np.indices((n,n,n)); R=np.sqrt((I-c0)**2+(J-c0)**2+(K-c0)**2)
point=np.zeros((n,n,n)); point[c0,c0,c0]=1.0
ball=(R<=5).astype(float); ball/=ball.sum()
shell=((R>4)&(R<=6)).astype(float); shell/=shell.sum()
t=time.time(); Lp=settled(point); Lb=settled(ball); Ls=settled(shell)
print(f"settled 3 webs of {n**3:,} nodes in {time.time()-t:.0f}s")

print("\nA. Does 1/r emerge?  (L*r constant = 1/r; the box edge lowers it far out)")
print("   r    L(axis)     L*r      L(diagonal)   L*r")
for r in [8,12,16,24,32,48]:
    la=Lp[c0+r,c0,c0]; d=int(round(r/np.sqrt(3))); rd=d*np.sqrt(3); ld=Lp[c0+d,c0+d,c0+d]
    print(f"   {r:<4d} {la:.6f}  {la*r:.5f}   {ld:.6f}     {ld*rd:.5f}")
rr=np.arange(8,49); la=Lp[c0+rr,c0,c0]
# finite box (L=0 at faces) adds a smooth offset; fit L = a/r + b + c r^2
Mfit=np.vstack([1/rr,np.ones_like(rr),rr**2.0]).T
a,b,cq=np.linalg.lstsq(Mfit,la,rcond=None)[0]
print(f"   fit L = a/r + (box terms): a = {a:.5f}  vs continuum 1/(4*pi) = {1/(4*np.pi):.5f}  ({abs(a*4*np.pi-1)*100:.2f}% off)")
print(f"   worst misfit: {np.abs(la-Mfit@[a,b,cq]).max()/la.min():.1e} of L")

print("\nB. Exterior depends only on total matter? (same total: point / solid ball / hollow shell)")
print("   r     point       ball        shell")
for r in [8,12,20,32]:
    print(f"   {r:<4d} {Lp[c0+r,c0,c0]:.6f}   {Lb[c0+r,c0,c0]:.6f}   {Ls[c0+r,c0,c0]:.6f}")
print(f"   inside the shell, r = 0, 1, 2, 3: " + "  ".join(f"{Ls[c0+k,c0,c0]:.6f}" for k in range(4)) + "   (flat -> no pull inside)")
np.save('Lb_axis.npy', Lb[c0:,c0,c0])

print("\nD. Local rule itself (pure neighbor averaging, 33^3 web) vs settled state")
n2=33; c2=16; s2=np.zeros((n2,)*3); s2[c2,c2,c2]=1.0
ref=settled(s2); L=np.zeros_like(s2)
for it in range(1,6001):
    nb=np.zeros_like(L)
    nb[1:-1,1:-1,1:-1]=(L[2:,1:-1,1:-1]+L[:-2,1:-1,1:-1]+L[1:-1,2:,1:-1]+L[1:-1,:-2,1:-1]+L[1:-1,1:-1,2:]+L[1:-1,1:-1,:-2])
    L[1:-1,1:-1,1:-1]=(nb[1:-1,1:-1,1:-1]+s2[1:-1,1:-1,1:-1])/6
    if it in (10,100,1000,6000):
        print(f"   after {it:5d} local updates: max difference from settled state = {np.abs(L-ref).max()/ref.max():.1e}")
